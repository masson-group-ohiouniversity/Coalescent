"""Local web UI for the VT-NMR lineshape analysis.

Standard library only -- no Flask, no extra install.  Binds to 127.0.0.1, so
nothing is exposed off the machine.  Start it with `python coalescent.py`.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import mimetypes
import subprocess
import os
import tempfile
import threading
import traceback
import uuid
import urllib.error
import urllib.request
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


import numpy as np

from coalescent import __version__
from coalescent.config import parse_config, parse_processes
from coalescent.session import (APP_ID, FILENAME as SESSION_FILE, alignment_offsets,
                                build_session, from_config, json_clean,
                                json_default as _json_default, json_write,
                                keep_figure_box,
                                resolve_source, write_session)
from coalescent.fitting import (link_regions, fit_region, r2_sensitivity,
                          temperature_uncertainty)
from coalescent.model import RegionModel, RegionSpec, SiteSpec
from coalescent.multiplicity import couplings_from, n_lines, parse_multiplicity
from coalescent.units import get as get_units
from coalescent.report import (budgets_text, dg_from_k, group_summary, write_stack_figure,
                         summarise, write_outputs, write_group_outputs)
from coalescent.spectra import (VTSpectrum, ab_pair_hint, als_baseline,
                          coupling_hint, detect_multiplet, estimate_noise,
                          find_peaks_in, find_sites, load_csv_series,
                          load_workbook, measure_reference_r2, normalise,
                          parse_temperature, reference_r2_detail)

STATIC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")
ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TUTORIALS = os.path.join(ROOT_DIR, "tutorials")

STATE: dict = {"raw": None, "proc": None, "file": None, "sf": 400.13,
               "r2_ref": None, "r2_detail": None, "sigma": None,
               "tmpfile": None, "aligned": False}
JOBS: dict = {}
LOCK = threading.Lock()


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def decimate(x, y, n_out=2500, idx=None):
    """Min/max decimation -- keeps peak heights, unlike plain subsampling.

    Pass ``idx`` (from a previous call's third return value) to sample a
    second series at exactly the same points.  Decimating a fit independently
    of its data picks each curve's own local extrema, so the two get plotted
    against one x while sampled at different places -- which shows up as the
    fit missing the tips of sharp peaks it actually reproduces.
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    if idx is not None:
        return x[idx], y[idx], idx
    if x.size <= n_out:
        return x, y, np.arange(x.size)
    n_buckets = n_out // 2
    edges = np.linspace(0, x.size, n_buckets + 1).astype(int)
    xs, ys, keep = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b <= a:
            continue
        seg = y[a:b]
        i_lo, i_hi = a + int(seg.argmin()), a + int(seg.argmax())
        for i in sorted((i_lo, i_hi)):
            xs.append(x[i]); ys.append(y[i]); keep.append(i)
    return np.array(xs), np.array(ys), np.array(keep)


def trace_payload(specs, n_out=2500, lo=None, hi=None):
    """Display traces, decimated to ``n_out`` points *over the range shown*.

    Decimating once over the whole spectrum and then zooming in leaves only a
    handful of points in a narrow window -- on a 20 ppm spectrum, a 0.2 ppm
    view would keep about 25 of them, and a sharp line turns into a triangle.
    So the window is passed in and the decimation redone for it.
    """
    out = []
    for s in specs:
        ppm, inten = s.ppm, s.intensity
        if lo is not None and hi is not None:
            m = (ppm >= min(lo, hi)) & (ppm <= max(lo, hi))
            if m.sum() >= 4:
                ppm, inten = ppm[m], inten[m]
        x, y, _ = decimate(ppm, inten, n_out)
        out.append({"sheet": s.sheet, "T": float(s.temperature),
                    "ppm": [round(float(v), 6) for v in x],
                    "y": [round(float(v), 6) for v in y]})
    return out


def _source_mtime():
    """Newest modification time across the Python that defines the fit."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    newest = 0.0
    for sub in ("coalescent", "webapp"):
        d = os.path.join(root, sub)
        if not os.path.isdir(d):
            continue
        for name in os.listdir(d):
            if name.endswith(".py"):
                try:
                    newest = max(newest, os.path.getmtime(os.path.join(d, name)))
                except OSError:
                    pass
    return newest


# Python does not reload modules, so a server left running after an edit goes
# on answering with the old code -- and every number it returns looks current.
# That cost an afternoon once: results were recomputed, were fresh from the
# running process, and disagreed with the source on disk.  The client is told
# so it can say so.
BOOT_MTIME = _source_mtime()


def _merge_series(existing, new):
    """Add spectra to a loaded series.  A temperature already present is
    replaced by the new spectrum (re-acquired, re-processed); the rest are
    added.  Returns (merged, sorted by temperature; temperatures replaced)."""
    by_t = {round(float(s.temperature), 3): s for s in (existing or [])}
    replaced = [round(float(s.temperature), 3) for s in new
                if round(float(s.temperature), 3) in by_t]
    for s in new:
        by_t[round(float(s.temperature), 3)] = s
    merged = [by_t[t] for t in sorted(by_t)]
    return merged, replaced


def _reset_state():
    prev = STATE.get("tmpfile")
    if prev and os.path.exists(prev):
        try:
            os.unlink(prev)
        except OSError:
            pass
    STATE.update(raw=None, proc=None, file=None, r2_ref=None,
                 r2_detail=None, r2_mults=None, sigma=None, tmpfile=None,
                 aligned=False, pre_cfg=None, source=None)
    JOBS.clear()


def _tkey(T):
    """The key a spectrum's offset is filed under: its temperature to 3 dp."""
    return f"{float(T):.3f}"


def apply_preprocess(raw, cfg):
    specs = [VTSpectrum(s.sheet, s.temperature, s.ppm.copy(),
                        s.intensity.copy()) for s in raw]
    # Manual alignment: a rigid shift of the ppm axis per spectrum, set by
    # the user by dragging the spectrum or by calibrating a point.  The
    # automatic "align on reference peak" it replaces followed the wrong
    # maximum on real data.
    offs = cfg.get("offsets_ppm") or {}
    if offs:
        specs = [VTSpectrum(s.sheet, s.temperature,
                            s.ppm + float(offs.get(_tkey(s.temperature), 0.0)),
                            s.intensity) for s in specs]
    if cfg.get("baseline_als"):
        specs = [VTSpectrum(s.sheet, s.temperature, s.ppm,
                            s.intensity - als_baseline(s.intensity))
                 for s in specs]
    mode = cfg.get("normalise") or None
    if mode:
        specs = [normalise(s, mode) for s in specs]
    return specs


def reference_without_killed(specs, killed, r2_ref, detail, sf, mults=None):
    """The reference 1/T2 of every spectrum, and the spread among the
    reference signals, as a region's retained spectra give them.

    A killed spectrum is a removed one.  One reference signal is measured
    spectrum by spectrum, so nothing changes; with several, their profiles
    are normalised over the series before the consensus is taken, so the
    series has to be the retained spectra -- otherwise a killed spectrum
    would still move the linewidth imposed on the others.  The killed
    spectra keep the value of the whole series, for their own display fit.

    Returns (r2 for every loaded spectrum, spread or None).
    """
    spread = None if not detail else detail.get("spread")
    kills = {round(float(t), 3) for t in (killed or [])}
    if r2_ref is None or spread is None or not kills:
        return r2_ref, spread
    kept = [i for i, sp in enumerate(specs)
            if round(float(sp.temperature), 3) not in kills]
    if len(kept) == len(specs) or len(kept) < 2:
        return r2_ref, spread
    d2 = reference_r2_detail([specs[i] for i in kept],
                             [tuple(w) for w in detail["windows"]],
                             None, sf, mults)
    r2 = np.array(r2_ref, dtype=float)
    r2[kept] = d2["r2"]
    return r2, d2["spread"]


def _site_couplings(s):
    """Flat J list from the site's multiplicity pattern plus its J values."""
    cpl = list(s.get("couplings") or [])
    mult = str(s.get("multiplicity") or "").strip()
    if not mult:
        return cpl
    pattern = parse_multiplicity(mult)
    if not pattern:
        return []                          # an explicit 's'
    if len(cpl) != len(pattern):
        raise ValueError(
            f"site {s.get('label')}: multiplicity '{mult}' needs "
            f"{len(pattern)} J value(s), got {len(cpl)}")
    return couplings_from(pattern, cpl)


def _mutual_j(rc, n):
    """J matrix (Hz) among the exchanging nuclei, from the region config.

    Accepts either a full n x n matrix or a single number, which is applied to
    every pair -- the usual case is two nuclei with one geminal coupling.
    """
    j = rc.get("j_mutual")
    if j is None or j == "":
        return None
    if isinstance(j, (int, float)):
        M = np.zeros((n, n))
        for a in range(n):
            for b in range(a + 1, n):
                M[a, b] = float(j)
        return M
    M = np.zeros((n, n))
    for a, row in enumerate(j[:n]):
        for b, v in enumerate(row[:n]):
            if b > a and v:
                M[a, b] = float(v)
    return M


def _conformers(rc, sites):
    """(configurations, J per conformer, labels) from the region config, or
    (None, None, None).  ``conformers`` lists the sites of each conformer by
    index or label, nucleus by nucleus; ``j_conf`` gives each conformer's J
    as one number (every pair) or a matrix."""
    conf = rc.get("conformers")
    if not conf:
        return None, None, None
    labels = {str(s.label).strip().upper(): i for i, s in enumerate(sites)}
    groups = []
    for grp in conf:
        idx = []
        for v in grp:
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                idx.append(int(v))
            else:
                key = str(v).strip().upper()
                if key not in labels:
                    raise ValueError(f"conformers: unknown site {v!r}")
                idx.append(labels[key])
        groups.append(idx)
    n = len(groups[0]) if groups else 0
    js = rc.get("j_conf") or []
    jm = []
    for c in range(len(groups)):
        j = js[c] if c < len(js) else None
        jm.append(_mutual_j({"j_mutual": j}, n) if j not in (None, "") else np.zeros((n, n)))
    names = rc.get("conformer_labels") or [f"conformer {c + 1}" for c in range(len(groups))]
    return groups, jm, [str(v) for v in names]


_parse_processes = parse_processes          # one parser for the page and the command line


def _parse_windows(w):
    """{T: [lo, hi]} from the page -> {round(T, 3): (lo, hi)}, or None."""
    if not w:
        return None
    out = {}
    for k, v in dict(w).items():
        lo, hi = sorted(float(x) for x in v)
        out[round(float(k), 3)] = (lo, hi)
    return out or None


def _windowed(spec, specs):
    """Each spectrum cut to the region's window: its own one when the
    windows follow the signals, the common one otherwise."""
    per = getattr(spec, "ppm_windows", None) or {}
    return [sp.window(*per.get(round(float(sp.temperature), 3), spec.ppm_window))
            for sp in specs]


def build_spec(rc, sf, r2_ref):
    sites = [SiteSpec(label=s.get("label") or f"S{i}",
                      shift_ppm=float(s["shift_ppm"]),
                      multiplicity=str(s.get("multiplicity") or ""),
                      population=float(s.get("population", 1.0)),
                      couplings=_site_couplings(s),
                      r2_scale=float(s.get("r2_scale", 1.0)),
                      fit_shift=bool(s.get("fit_shift", True)),
                      fit_dshift_dT=bool(s.get("fit_dshift_dT", False)))
             for i, s in enumerate(rc["sites"])]
    spec = RegionSpec(name=rc.get("name") or "region",
                      ppm_window=(float(rc["ppm_window"][0]),
                                  float(rc["ppm_window"][1])),
                      sites=sites, spectrometer_mhz=sf,
                      population_model=rc.get("population_model", "equal"),
                      # the tab the shifts were read from, when the UI knows
                      # it ("find sites" does); otherwise the model works it
                      # out from the data
                      t_ref=(float(rc["shift_T"])
                             if rc.get("shift_T") is not None else None),
                      baseline_order=int(rc.get("baseline_order", 1)),
                      fit_shift_offset=bool(
                          rc.get("fit_shift_offset",
                                 not STATE.get("aligned"))),
                      fit_gaussian=bool(rc.get("fit_gaussian", True)),
                      r2_mode=rc.get("r2_mode", "per_temperature"),
                      exchange_mode=rc.get("exchange_mode", "classical"),
                      j_matrix=_mutual_j(rc, len(sites)),
                      permutation=rc.get("permutation"),
                      processes=_parse_processes(rc.get("processes"), sites))
    spec.ppm_windows = _parse_windows(rc.get("ppm_windows"))
    spec.fit_j = bool(rc.get("fit_j", True))
    if spec.exchange_mode == "conformers":
        spec.configurations, spec.j_conformers, spec.conformer_labels = \
            _conformers(rc, sites)
        if not spec.configurations:
            raise ValueError(f"region '{spec.name}': conformers mode needs the "
                             "sites of each conformer")
    elif spec.exchange_mode not in ("classical", "mutual"):
        raise ValueError(f"unknown exchange mode {spec.exchange_mode!r}")
    if spec.exchange_mode == "mutual":
        if len(sites) < 2:
            raise ValueError(
                f"region '{spec.name}': mutual exchange needs at least two "
                "nuclei -- they are the labels the chemical event permutes")
        if spec.population_model != "equal":
            raise ValueError(
                f"region '{spec.name}': mutual exchange is degenerate by "
                "symmetry, so the populations are equal; set the population "
                "model to 'equal' or use ordinary two-site exchange")
    if spec.r2_mode.startswith("reference"):
        if r2_ref is None:
            raise ValueError(
                f"region '{spec.name}' uses 1/T2 = '{spec.r2_mode}', which "
                "needs the linewidth of a non-exchanging peak: set its window "
                "in the 'Non-exchanging peak' boxes under Preprocessing")
        spec.r2_fixed = r2_ref
    return spec


def linked_payload(L, regions):
    """A link group as the page shows it: the pooled points, the joint (or
    pooled) Eyring and van 't Hoff values, the per-region consistency; the
    command line writes the same into its session."""
    def er_(r):
        return {"dH": r.dH, "dH_err": r.dH_err, "dS": r.dS,
                "dS_err": r.dS_err, "corr": r.correlation,
                "dG_298": r.dG_298, "dG_298_err": r.dG_298_err,
                "T_best": r.T_best, "dG_best": r.dG_best,
                "dG_best_err": r.dG_best_err, "source": r.source}
    e, vh = L.eyring, L.vant_hoff
    return {
        "group": L.group, "regions": L.regions, "flipped": L.flipped,
        "eyring": er_(e), "vant_hoff": er_(vh) if vh else None,
        "T": [float(x) for x in L.T],
        "region_index": [int(x) for x in L.region_index],
        "k": [float(x) for x in L.k_fwd],
        "k_err": [float(x) for x in L.k_err],
        "used": [bool(x) for x in L.used],
        "lnK": [float(x) for x in L.lnK],
        "lnK_err": [float(x) for x in L.lnK_err],
        "measured": [bool(x) for x in L.measured],
        "consistency": L.consistency,
        "joint": L.joint,
        "joint_error": L.joint_error,
        "thermometry": L.thermometry,
        "eyring_linear": er_(L.eyring_linear) if L.eyring_linear else None,
        "eyring_reverse": er_(L.eyring_reverse) if L.eyring_reverse else None,
        "site_labels": [s_.get("label", "A") for s_ in
                        (next((rc.get("sites") for rc in regions
                               if rc.get("name") == L.regions[0]), None)
                         or [{"label": "A"}, {"label": "B"}])][:2],
        "pooled_eyring": er_(L.pooled_eyring) if L.pooled_eyring else None,
        "pooled_vant_hoff": (er_(L.pooled_vant_hoff)
                             if L.pooled_vant_hoff else None),
    }


def result_payload(fit, spec, tmc=None, units="kcal", r2sens=None):
    m = fit.model
    Tall = fit.theta_independent_T
    used = fit.used_mask
    g, lin = fit.eyring_global, fit.eyring_linear

    # A tab excluded from the Eyring analysis still has a per-tab lineshape
    # fit; show it, marked, rather than leaving that spectrum bare with no
    # explanation of why nothing was drawn on it.
    # The global model covers every tab that constrains k OR the populations,
    # which is not the same set as ``used``; ask it which originals it holds.
    model_idx = list(getattr(m, "_Tidx", np.flatnonzero(used)))
    dead = {round(float(t), 3)
            for t in fit.diagnostics.get("killed_temperatures_K", [])}
    panels = []
    for i in range(len(Tall)):
        if i in model_idx:
            j = model_idx.index(i)
            yfit, _ = m.predict(fit.theta_eyring, j)
            ppm, ydata = m.ppm[j], m.y[j]
            r2 = m.r2(fit.theta_eyring, j)
        else:
            # its own tab-by-tab fit; for a killed spectrum, the fit made
            # for it alone after the others (see fitting.fit_region)
            mi, thi, ji = fit.tab(i)
            yfit, _ = mi.predict(thi, ji)
            ppm, ydata = mi.ppm[ji], mi.y[ji]
            r2 = mi.r2(thi, ji)
        x, yd, keep = decimate(ppm, ydata, 1400)
        _, yf, _ = decimate(ppm, yfit, 1400, idx=keep)
        # The intrinsic linewidth belongs next to k: with r2_mode
        # "per_temperature" it is a free parameter of that tab, and k and
        # 1/T2 both broaden the line, so a rate is only as believable as the
        # linewidth the fit had to assume to get it.
        panels.append({"T": float(Tall[i]), "k": float(fit.k_per_T[i]),
                       "r2": float(r2), "fwhm_hz": float(r2) / np.pi,
                       "used": bool(used[i]),
                       "killed": round(float(Tall[i]), 3) in dead,
                       "ppm": [round(float(v), 5) for v in x],
                       "data": [round(float(v), 6) for v in yd],
                       "fit": [round(float(v), 6) for v in yf]})

    def er(r):
        return {"dH": r.dH, "dH_err": r.dH_err, "dS": r.dS,
                "dS_err": r.dS_err, "corr": r.correlation,
                "dG_298": r.dG_298, "dG_298_err": r.dG_298_err,
                "T_best": r.T_best, "dG_best": r.dG_best,
                "dG_best_err": r.dG_best_err, "source": r.source}

    pops = np.array([m.populations(fit.theta_eyring, i) for i in range(m.nT)])
    procs = [{
        "pairs": ([[int(a), int(b)] for a, b in pr["pairs"]]
                  if pr["pairs"] else [[int(a), int(b)] for a in range(len(spec.sites))
                                       for b in range(a + 1, len(spec.sites))]),
        "k": [float(v) for v in pr["k"]],
        "k_err": [float(v) for v in pr["k_err"]],
        "used": [bool(v) for v in pr["used"]],
        "constrained": [bool(v) for v in pr["constrained"]],
        "eyring_global": er(pr["eyring_global"]),
        "eyring_linear": er(pr["eyring_linear"]),
    } for pr in (fit.procs or [])]
    return {
        "processes": procs,
        "region": spec.name,
        "ppm_window": list(spec.ppm_window),
        "exchange_mode": spec.exchange_mode,
        "j_mutual": (None if spec.j_matrix is None else
                     [[float(v) for v in row] for row in np.asarray(spec.j_matrix)]),
        "j_fitted": {n: float(v) for n, v in zip(m.pnames, fit.theta_eyring)
                     if n.startswith(("J_mutual[", "J_conf["))},
        # the species that carry populations: the sites, or the conformers
        "site_labels": list(getattr(m, "species_labels", [s.label for s in spec.sites])),
        "nucleus_labels": [s.label for s in spec.sites],
        "conformers": (None if not getattr(m, "conf", None) else
                       [[int(q) for q in g] for g in m.conf]),
        "T": [float(v) for v in Tall],
        "used": [bool(v) for v in used],
        # the same, kept as the fit made it: the page changes "used" when a
        # point is killed, revived or forced, and compares the two to know
        # whether the lineshape fit still describes the points it shows
        "fit_used": [bool(v) for v in used],
        "forced": [bool(round(float(t), 3) in
                        {round(float(x), 3)
                         for x in fit.diagnostics.get(
                             "forced_temperatures_K", [])})
                   for t in Tall],
        "killed": [bool(round(float(t), 3) in
                        {round(float(x), 3)
                         for x in fit.diagnostics.get(
                             "killed_temperatures_K", [])})
                   for t in Tall],
        "k": [float(v) for v in fit.k_per_T],
        "k_err": [float(v) for v in fit.k_err],
        "k_err_data": [float(v) for v in getattr(fit, "k_err_data", fit.k_err)],
        "constrained": [bool(v) for v in getattr(fit, "constrained",
                                                 np.zeros(len(Tall), bool))],
        "dG_per_T": [float(v) for v in dg_from_k(Tall, fit.k_per_T)],
        "rmse": [float(v) for v in fit.rmse],
        "eyring_global": er(g), "eyring_linear": er(lin),
        "eyring_reverse": None if fit.eyring_reverse is None
        else er(fit.eyring_reverse),
        "vh_killed": [bool(round(float(t), 3) in
                           {round(float(x), 3) for x in
                            fit.diagnostics.get("vh_killed_temperatures_K", [])})
                      for t in Tall],
        "vant_hoff": [
            {"pair": v.pair, "dH": v.dH, "dH_err": v.dH_err, "dS": v.dS,
             "dS_err": v.dS_err, "corr": v.correlation, "dG_298": v.dG_298,
             "dG_298_err": v.dG_298_err, "T_best": v.T_best,
             "dG_best": v.dG_best, "dG_best_err": v.dG_best_err,
             "used": (None if getattr(v, "used", None) is None
                      else [bool(x) for x in v.used]),
             "measured": (None if getattr(v, "measured", None) is None
                          else [bool(x) for x in v.measured]),
             "lnK": None if v.lnK is None else [float(x) for x in v.lnK],
             "lnK_err": None if v.lnK_err is None
             else [float(x) for x in v.lnK_err],
             "source": v.source}
            for v in fit.vant_hoff_global],
        "populations": pops.tolist(),
        "pop_T": [float(v) for v in m.T],
        "panels": panels,
        "diagnostics": fit.diagnostics,
        "thermometry": tmc,
        "r2_sensitivity": r2sens,
        "summary_text": summarise(fit, tmc, units, r2sens),
        "fitted_parameters": {n: float(v) for n, v in
                              zip(m.pnames, fit.theta_eyring)},
    }


def run_fit_job(job_id, regions, opts):
    try:
        specs = STATE["proc"]
        sf = STATE["sf"]
        units = opts.get("units", "kcal")
        eyw = ("weighted" if opts.get("eyring_weighting") == "weighted"
               else "ols")
        nreg = max(len(regions), 1)

        def _reference_for(rc):
            return reference_without_killed(
                specs, rc.get("killed"), STATE["r2_ref"],
                STATE.get("r2_detail"), sf, STATE.get("r2_mults"))

        def _fit_one(n, rc, spec, spread=None):
            win = _windowed(spec, specs)

            def prog(f, msg, n=n):
                # each region gets its own slice of the bar; the last fifth of
                # that slice is the 1/T2 sensitivity test that follows
                JOBS[job_id]["progress"] = (n + 0.8 * f) / nreg
                JOBS[job_id]["message"] = f"{rc.get('name')}: {msg}"

            fit = fit_region(spec, [w.temperature for w in win],
                             [w.ppm for w in win], [w.intensity for w in win],
                             STATE["sigma"], verbose=False,
                             killed=rc.get("killed") or [],
                             killed_vh=rc.get("killed_vh") or [],
                             forced=rc.get("forced") or [], progress=prog,
                             eyring_weighting=eyw)
            tmc = None
            if opts.get("sigma_T_random") or opts.get("sigma_T_systematic"):
                tmc = temperature_uncertainty(
                    fit, float(opts.get("sigma_T_random") or 0),
                    float(opts.get("sigma_T_systematic") or 0))
            r2s = None
            # only when 1/T2 is imposed from a reference peak: that is an
            # assumption whose error belongs in the budget.  Fitted 1/T2
            # carries its own error inside the fit statistics already.
            if opts.get("r2_sensitivity", True) and spec.r2_mode.startswith("reference"):
                JOBS[job_id]["progress"] = (n + 0.85) / nreg
                JOBS[job_id]["message"] = (f"{rc.get('name')}: testing "
                                           "sensitivity to 1/T2 ...")
                frac = opts.get("r2_frac")
                if frac is None and spread is not None:
                    # several reference peaks disagree by a measurable amount;
                    # that is a better figure than an assumed 10%
                    frac = float(np.median(spread))
                frac = float(frac if frac else 0.10)
                try:
                    r2s = r2_sensitivity(fit, frac)
                except Exception:
                    r2s = None
            return fit, tmc, r2s

        out, groups, fits_all = [], [], []
        for n, rc in enumerate(regions):
            JOBS[job_id]["progress"] = n / nreg
            JOBS[job_id]["message"] = (f"fitting '{rc.get('name')}' "
                                       f"({n + 1} of {len(regions)}) ...")
            r2_ref, spread = _reference_for(rc)
            spec = build_spec(rc, sf, r2_ref)
            fit, tmc, r2s = _fit_one(n, rc, spec, spread)
            groups.append((str(rc.get("link") or "").strip(), spec.name, fit))
            out.append(result_payload(fit, spec, tmc, units, r2s))
            fits_all.append((fit, tmc, r2s))

        # ---- one direction per link group ------------------------------
        # Which signal a user called "A" is a convention, and in a region
        # where B is upfield instead of downfield the same equilibrium comes
        # out with ln K, dH0, dS0 of the opposite sign and the barrier of the
        # reverse step.  The group knows which regions are swapped (from
        # their ln K profiles, see link_regions); rather than correcting the
        # pooled numbers only and leaving that region's own panel pointing
        # the other way, refit it with its sites in the other order so that
        # everything it reports runs in the reference region's direction.
        for g in sorted({gg for gg, _, _ in groups if gg}):
            idx = [i for i, (gg, _, _) in enumerate(groups) if gg == g]
            if len(idx) < 2:
                continue
            try:
                L0 = link_regions([groups[i][2] for i in idx],
                                  [groups[i][1] for i in idx], group=g,
                                  joint=False)
            except Exception:                            # noqa: BLE001
                continue
            ref = groups[idx[0]][1]
            ref_sites = regions[idx[0]].get("sites") or []
            ref_dir = (f"{ref_sites[0].get('label', 'A')}\u2192"
                       f"{ref_sites[1].get('label', 'B')}") if len(ref_sites) >= 2 else "A\u2192B"
            for i, fl in zip(idx, L0.flipped):
                if not fl:
                    continue
                rc = dict(regions[i])
                sites = list(rc.get("sites") or [])
                if len(sites) != 2:
                    continue
                rc["sites"] = [sites[1], sites[0]]
                JOBS[job_id]["message"] = (
                    f"{rc.get('name')}: its {sites[0].get('label', 'A')} is "
                    f"{ref}'s {ref_sites[1].get('label', 'B') if len(ref_sites) > 1 else 'B'} "
                    "-- swapping the labels and refitting")
                r2_ref, spread = _reference_for(rc)
                spec = build_spec(rc, sf, r2_ref)
                fit, tmc, r2s = _fit_one(i, rc, spec, spread)
                pay = result_payload(fit, spec, tmc, units, r2s)
                pay["labels_swapped"] = True
                pay["swap_note"] = (
                    f"Sites reordered: this region's "
                    f"{sites[0].get('label', 'A')} is the same conformer as "
                    f"{ref}'s {ref_sites[1].get('label', 'B') if len(ref_sites) > 1 else 'B'} "
                    f"(seen from its populations), so it is reported as "
                    f"{sites[1].get('label', 'B')}\u2192{sites[0].get('label', 'A')} "
                    f"to run in the same direction as {ref}'s {ref_dir}.")
                out[i] = pay
                groups[i] = (g, spec.name, fit)
                fits_all[i] = (fit, tmc, r2s)
        with LOCK:
            JOBS[job_id]["fits"] = fits_all
        linked = []
        for g in sorted({g for g, _, _ in groups if g}):
            members = [(nm, f) for gg, nm, f in groups if gg == g]
            if len(members) < 2:
                continue
            try:
                def _lp(msg, g=g):
                    JOBS[job_id]["message"] = f"link group {g}: {msg}"
                L = link_regions([f for _, f in members],
                                 [nm for nm, _ in members], group=g,
                                 progress=_lp, eyring_weighting=eyw,
                                 sigma_T_random=float(opts.get("sigma_T_random") or 0),
                                 sigma_T_systematic=float(opts.get("sigma_T_systematic") or 0))
            except Exception as exc:          # a bad link must not sink the fit
                linked.append({"group": g, "regions": [nm for nm, _ in members],
                               "error": str(exc)})
                continue
            with LOCK:
                JOBS[job_id].setdefault("links", []).append(L)
            linked.append(linked_payload(L, regions))
        JOBS[job_id].update(status="done", results=out, linked=linked,
                            progress=1.0, message="finished")
    except Exception as exc:                                # noqa: BLE001
        JOBS[job_id].update(status="error", message=str(exc),
                            traceback=traceback.format_exc())


# --------------------------------------------------------------------------
# sessions: everything except the spectra, plus how to find the spectra
# --------------------------------------------------------------------------
def _sha1_file(path):
    h = hashlib.sha1()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _find_folder(names, hashes):
    """Where a set of files is, by name and content.  The folder the
    browser picked is never disclosed to the server, so the session records
    names and hashes and the folder is found again here: the folder noted
    at save time if any, else a Spotlight search for the first name, and a
    folder counts only if every file is there with the right content."""
    cands = []
    try:
        out = subprocess.run(["mdfind", "-name", names[0]], capture_output=True,
                             text=True, timeout=15).stdout.splitlines()
        cands = sorted({os.path.dirname(p) for p in out
                        if os.path.basename(p) == names[0]})
    except Exception:                                   # noqa: BLE001
        cands = []
    for d in cands:
        ok = True
        for nm, hx in zip(names, hashes):
            fp = os.path.join(d, nm)
            if not os.path.isfile(fp) or (hx and _sha1_file(fp) != hx):
                ok = False
                break
        if ok:
            return d
    return None



# --------------------------------------------------------------------------
class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, fmt, *args):
        pass                                    # keep the console clean

    # ---------------- plumbing ----------------
    def _send(self, code, body: bytes, ctype="application/json"):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        try:
            self.wfile.write(body)
        except (BrokenPipeError, ConnectionResetError):
            pass

    def _json(self, obj, code=200):
        # NaN is not JSON: cleaned to null first, and the dump refuses any
        # that would slip through, so the page never receives unparsable text
        self._send(code, json.dumps(json_clean(obj), allow_nan=False,
                                    default=_json_default).encode(),
                   "application/json")

    def _err(self, msg, code=400):
        self._json({"error": str(msg)}, code)

    def _body(self):
        n = int(self.headers.get("Content-Length") or 0)
        return self.rfile.read(n) if n else b""

    # ---------------- GET ----------------
    def do_GET(self):
        path = self.path.split("?")[0]
        if path == "/":
            path = "/index.html"
        if path == "/api/ping":
            return self._json({"app": APP_ID, "version": __version__,
                               "file": STATE.get("file"),
                               "loaded": STATE.get("raw") is not None,
                               "stale_code": _source_mtime() > BOOT_MTIME + 1e-6})
        if path.startswith("/api/job/"):
            jid = path.rsplit("/", 1)[-1]
            j = JOBS.get(jid)
            if not j:
                return self._err("unknown job", 404)
            return self._json({k: v for k, v in j.items()
                               if k not in ("fits", "links")})
        # static files; the tutorials (pages, images, workbooks and
        # configurations) are served from the repository's tutorials/ folder
        rel = path.lstrip("/")
        base = TUTORIALS if rel.startswith("tutorials/") else STATIC
        full = os.path.normpath(os.path.join(ROOT_DIR if base is TUTORIALS else STATIC, rel))
        if not full.startswith(base + os.sep) or not os.path.isfile(full):
            return self._err("not found", 404)
        ctype = mimetypes.guess_type(full)[0] or "application/octet-stream"
        with open(full, "rb") as fh:
            self._send(200, fh.read(), ctype)

    # ---------------- POST ----------------
    def do_POST(self):
        path = self.path.split("?")[0]
        try:
            if path == "/api/upload":
                return self.api_upload()
            if path == "/api/config":
                return self.api_config()
            if path == "/api/upload_csv":
                return self.api_upload_csv()
            if path == "/api/temperatures":
                return self.api_temperatures()
            if path == "/api/preprocess":
                return self.api_preprocess()
            if path == "/api/fit":
                return self.api_fit()
            if path == "/api/save":
                return self.api_save()
            if path == "/api/figure":
                return self.api_figure()
            if path == "/api/open":
                return self.api_open()
            if path == "/api/summary":
                return self.api_summary()
            if path == "/api/detect_j":
                return self.api_detect_j()
            if path == "/api/find_sites":
                return self.api_find_sites()
            if path == "/api/auto_windows":
                return self.api_auto_windows()
            if path == "/api/traces":
                return self.api_traces()
            if path == "/api/session/spectra":
                return self.api_session_spectra()
            if path == "/api/reset":
                _reset_state()
                return self._json({"ok": True})
            if path == "/api/shutdown":
                self._json({"ok": True})
                threading.Thread(target=self.server.shutdown,
                                 daemon=True).start()
                return
            return self._err("unknown endpoint", 404)
        except Exception as exc:                            # noqa: BLE001
            return self._err(f"{exc}\n{traceback.format_exc()}", 500)

    # ---------------- endpoints ----------------
    def api_upload(self):
        data = self._body()
        name = self.headers.get("X-Filename") or "upload.xlsx"
        if not data:
            return self._err("empty upload")
        # keep the user's data out of the application folder
        prev = STATE.get("tmpfile")
        if prev and os.path.exists(prev):
            try:
                os.unlink(prev)
            except OSError:
                pass
        fd, tmp = tempfile.mkstemp(suffix=".xlsx", prefix="coalescent_")
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
        STATE["tmpfile"] = tmp
        try:
            raw = load_workbook(tmp, header=None)
        except Exception:
            try:
                raw = load_workbook(tmp, header=0)
            except Exception as exc:
                return self._err(
                    f"could not read the workbook: {exc}. Each tab needs a "
                    "column of chemical shifts and a column of intensities.")
        append = (self.headers.get("X-Append") == "1"
                  and STATE.get("raw") is not None)
        STATE["source"] = {"kind": "xlsx", "name": name,
                           "sha1": hashlib.sha1(data).hexdigest(), "path": None}
        replaced, n_new = [], len(raw)
        if append:
            raw, replaced = _merge_series(STATE["raw"], raw)
            name = f"{(STATE.get('file') or name).split(' (')[0]} + {name}"
        STATE.update(raw=raw, proc=raw, file=name, r2_ref=None, sigma=None)
        return self._json({
            "file": name,
            "appended": append, "added": n_new,
            "replaced": [float(t) for t in replaced],
            "sheets": [{"sheet": s.sheet, "T": float(s.temperature),
                        "n": int(s.ppm.size),
                        "ppm_min": float(s.ppm.min()),
                        "ppm_max": float(s.ppm.max()),
                        "step": float(np.median(np.diff(s.ppm)))}
                       for s in raw],
            "traces": trace_payload(raw)})

    def api_upload_csv(self):
        """A series given as one CSV per temperature, NAME_temperature.csv."""
        cfg = json.loads(self._body() or b"{}")
        files = [(f["name"], f["text"]) for f in cfg.get("files") or []]
        append = bool(cfg.get("append")) and STATE.get("raw") is not None
        if len(files) < (1 if append else 2):
            return self._err("select at least two CSV files, one per "
                             "temperature")
        unit = cfg.get("unit", "K")
        try:
            specs, names = load_csv_series(files, unit)
        except ValueError as exc:
            return self._err(exc)

        uniq = sorted({n for n in names if n})
        if len(uniq) > 1 and not cfg.get("force"):
            # Different stems usually means two experiments got mixed in the
            # same selection, which would silently produce nonsense.  It is
            # only a warning because a legitimate series can be named
            # inconsistently.
            return self._json({
                "needs_confirm": True,
                "names": uniq,
                "detail": [{"file": s.sheet, "name": n,
                            "T": float(s.temperature)}
                           for s, n in zip(specs, names)],
                "message": ("these files do not all come from the same sample "
                            "name: " + ", ".join(uniq))})

        seen, dups = set(), []
        for s in specs:
            if s.temperature in seen:
                dups.append(s.temperature)
            seen.add(s.temperature)

        replaced = []
        n_new = len(specs)
        src = STATE.get("source") if append else None
        entries = [{"name": nm, "sha1": hashlib.sha1(txt.encode("utf-8")).hexdigest()}
                   for nm, txt in files]
        if src and src.get("kind") == "csv":
            have = {e["name"]: e for e in src.get("files", [])}
            for e in entries:
                have[e["name"]] = e
            entries = list(have.values())
        STATE["source"] = {"kind": "csv", "files": entries, "unit": unit,
                           "folder": (src or {}).get("folder")}
        if append:
            specs, replaced = _merge_series(STATE["raw"], specs)
        label = uniq[0] if uniq else (
            (STATE.get("file") or "series").split(" (")[0] if append else "series")
        STATE.update(raw=specs, proc=specs,
                     file=f"{label} ({len(specs)} CSV files)",
                     r2_ref=None, sigma=None, aligned=False)
        return self._json({
            "file": STATE["file"],
            "appended": append, "added": n_new,
            "replaced": [float(t) for t in replaced],
            "duplicates": [float(t) for t in dups],
            "sheets": [{"sheet": s.sheet, "T": float(s.temperature),
                        "n": int(s.ppm.size),
                        "ppm_min": float(s.ppm.min()),
                        "ppm_max": float(s.ppm.max()),
                        "step": float(np.median(np.diff(s.ppm)))}
                       for s in specs],
            "traces": trace_payload(specs)})

    def api_temperatures(self):
        """Re-read temperatures from the tab names, or accept manual edits."""
        cfg = json.loads(self._body() or b"{}")
        raw = STATE.get("raw")
        if not raw:
            return self._err("no workbook loaded")
        if cfg.get("manual"):
            for s, t in zip(raw, cfg["manual"]):
                s.temperature = float(t)
        else:
            rgx = cfg.get("regex") or r"(?P<T>-?\d+(?:[.,]\d+)?)"
            unit = cfg.get("unit", "K")
            try:
                for s in raw:
                    s.temperature = parse_temperature(s.sheet, rgx, unit)
            except Exception as exc:
                return self._err(exc)
        raw.sort(key=lambda s: s.temperature)
        STATE["proc"] = raw
        return self._json({"sheets": [{"sheet": s.sheet,
                                       "T": float(s.temperature)}
                                      for s in raw],
                           "traces": trace_payload(raw)})

    def api_preprocess(self):
        cfg = json.loads(self._body() or b"{}")
        raw = STATE.get("raw")
        if not raw:
            return self._err("no workbook loaded")
        STATE["sf"] = float(cfg.get("spectrometer_MHz") or 400.13)
        STATE["pre_cfg"] = cfg
        proc = apply_preprocess(raw, cfg)
        STATE["proc"] = proc

        r2_ref, r2_detail = None, None
        refs = cfg.get("references")
        if not refs:                                   # old two-box form
            rp = cfg.get("reference_peak_ppm")
            if rp and rp[0] is not None and rp[1] is not None:
                refs = [{"lo": rp[0], "hi": rp[1], "mult": ""}]
        refs = [r for r in (refs or [])
                if r.get("lo") is not None and r.get("hi") is not None]
        if refs:
            r2_detail = reference_r2_detail(
                proc, [(float(r["lo"]), float(r["hi"])) for r in refs],
                None, STATE["sf"], [r.get("mult") or "" for r in refs])
            r2_ref = r2_detail["r2"]
        STATE["r2_ref"] = r2_ref
        STATE["r2_detail"] = r2_detail
        STATE["r2_mults"] = [r.get("mult") or "" for r in refs] if refs else None
        # A manual offset is a plain pre-shift of that one spectrum and has
        # no other consequence.  Treating it as "the series is aligned" (the
        # rule inherited from the reference-peak alignment) switched off the
        # fitted per-tab rigid offset for EVERY region, and positioning one
        # spectrum then wrecked every regression.
        STATE["aligned"] = False

        sigma = None
        nw = cfg.get("noise_window_ppm")
        if nw and nw[0] is not None and nw[1] is not None:
            sigma = np.array([estimate_noise(s, float(nw[0]), float(nw[1]))
                              for s in proc])
            good = sigma[sigma > 0]
            sigma = np.where(sigma > 0, sigma,
                             float(np.median(good)) if good.size else 1.0)
        STATE["sigma"] = sigma
        det = None
        if r2_detail is not None:
            det = {
                "windows": [list(w) for w in r2_detail["windows"]],
                "per_ref": [[float(v) for v in row]
                            for row in r2_detail["per_ref"]],
                "J": [float(j) for j in r2_detail["J"]],
                "spread": (None if r2_detail["spread"] is None
                           else [float(v) for v in r2_detail["spread"]]),
                "correlation": (None if r2_detail["correlation"] is None
                                else [float(c) for c in
                                      r2_detail["correlation"]])}
        return self._json({
            "traces": trace_payload(proc),
            "r2_detail": det,
            "r2_ref": None if r2_ref is None else [float(v) for v in r2_ref],
            "sigma": None if sigma is None else [float(v) for v in sigma],
            "T": [float(s.temperature) for s in proc]})

    def api_fit(self):
        cfg = json.loads(self._body() or b"{}")
        if not STATE.get("proc"):
            return self._err("no workbook loaded")
        regions = cfg.get("regions") or []
        if not regions:
            return self._err("no regions defined -- draw one on the stack plot")
        for rc in regions:
            if len(rc.get("sites") or []) < 2:
                return self._err(
                    f"region '{rc.get('name')}' needs at least two sites; "
                    "click on the spectrum in 'Add site' mode to place them")
        jid = uuid.uuid4().hex[:12]
        # Record exactly what was asked for.  When a result on screen and a
        # result reproduced from the same file disagree, the difference is
        # almost always in the request, and without this there is no way to
        # see it -- the config lives only in the browser.
        try:
            with open(os.path.join(os.path.dirname(os.path.dirname(
                    os.path.abspath(__file__))), "last_fit_request.json"),
                    "w") as fh:
                json.dump({"job": jid, "regions": regions,
                           "options": cfg.get("options") or {},
                           "preprocess": STATE.get("pre_cfg"),
                           "spectrometer_MHz": STATE.get("sf"),
                           "file": STATE.get("file"),
                           "temperatures": [float(x.temperature)
                                            for x in STATE.get("proc") or []]},
                          fh, indent=1)
        except Exception:
            pass
        JOBS[jid] = {"status": "running", "message": "starting ...",
                     "progress": 0.0, "results": None}
        threading.Thread(target=run_fit_job,
                         args=(jid, regions, cfg.get("options") or {}),
                         daemon=True).start()
        return self._json({"job": jid})

    def api_traces(self):
        """Re-decimate the stack for the range currently on screen."""
        cfg = json.loads(self._body() or b"{}")
        specs = STATE.get("proc")
        if not specs:
            return self._err("no workbook loaded")
        lo, hi = cfg.get("lo"), cfg.get("hi")
        return self._json({"traces": trace_payload(
            specs, int(cfg.get("n") or 2500),
            None if lo is None else float(lo),
            None if hi is None else float(hi))})

    def api_find_sites(self):
        """Locate the exchanging signals inside a window the user has drawn.

        Every tab is tried and the one resolving the most signals wins, with
        the colder tab breaking a tie -- the slow-exchange end is where the
        signals are separate, but which end that is depends on the system.
        """
        cfg = json.loads(self._body() or b"{}")
        specs = STATE.get("proc")
        if not specs:
            return self._err("no workbook loaded")
        lo, hi = float(cfg["lo"]), float(cfg["hi"])
        sf = STATE["sf"]
        # A tab with no signal in this window (a spectrum referenced away
        # from the others and not yet moved) contributes noise ripples that
        # pass as peaks: on real data three of them were reported as sites
        # and, worse, one of their spacings became a spurious "coupling"
        # that merged the two real peaks of the coldest tab into one.
        def _amp(sp):
            w = sp.window(lo, hi)
            return (float(np.max(w.intensity) - np.median(w.intensity))
                    if w.intensity.size else 0.0)
        amps = [_amp(sp) for sp in specs]
        top = max(amps) if amps else 0.0
        usable = [sp for sp, a in zip(specs, amps) if a >= 0.05 * top] or specs
        try:
            hint = coupling_hint(usable, lo, hi, sf)
        except Exception:
            hint = None
        # Read the sites off the slowest-exchanging tab.  Exchange only ever
        # merges signals as the temperature rises, so the coldest spectrum is
        # where they are most separate -- that is physics, not a heuristic.
        # Picking "the tab with the most peaks" instead lands on one near
        # coalescence, whose broad hump carries ripples that masquerade as
        # extra sites.  If the coupling hint leaves the coldest tab with a
        # single site, the hint is dropped before a hotter tab is tried.
        best, best_T = [], None
        # An EMPTY hint is a finding ("no splitting in this window survives
        # exchange, so every peak is a site"); None means the hint failed and
        # find_sites falls back to judging gaps by size, which merges an
        # exchanging pair 5 Hz apart into a doublet.  So the hint is passed
        # as it is, and a non-empty one that leaves a single site is retried
        # as empty.
        tries = [hint] if hint is not None else [None]
        if hint:
            tries.append([])
        for sp in sorted(usable, key=lambda s: s.temperature):
            got = []
            for cpl in tries:
                try:
                    got = find_sites(sp, lo, hi, sf, couplings=cpl)
                except Exception:
                    got = []
                if len(got) >= 2:
                    break
            if len(got) >= 2:
                best, best_T = got, sp.temperature
                break
            if got and not best:
                best, best_T = got, sp.temperature
        # Four singlets whose pairs share one spacing that did NOT survive
        # exchange: an AB pair in mutual exchange, not four sites.
        mutual = None
        if hint is not None and len(hint) == 0 and len(best) == 4:
            ab = ab_pair_hint(best, sf)
            if ab is not None:
                best, mutual = ab[0], {"J": ab[1]}
        return self._json({"sites": best, "from_T": best_T,
                           "couplings": hint, "n_tabs": len(specs),
                           "mutual": mutual})

    def api_auto_windows(self):
        """One window per spectrum, following the signals: centred on the
        signals of each tab, reaching ``margin`` ppm beyond each of the two
        signals as they stand under slow exchange.  The region drawn by hand
        is only where to look."""
        cfg = json.loads(self._body() or b"{}")
        specs = STATE.get("proc")
        if not specs:
            return self._err("no workbook loaded")
        lo, hi = sorted((float(cfg["lo"]), float(cfg["hi"])))
        margin = float(cfg.get("margin") if cfg.get("margin") is not None else 0.05)
        if not (margin >= 0):
            return self._err("the margin cannot be negative")
        rc = cfg.get("region") or {}
        sites = [SiteSpec(label=s.get("label") or f"S{i}",
                          shift_ppm=float(s["shift_ppm"]),
                          couplings=_site_couplings(s))
                 for i, s in enumerate(rc.get("sites") or [])]
        if len(sites) < 2:
            return self._err("the windows follow the separation of the "
                             "exchanging signals, so the region needs at "
                             "least two sites first")
        spec = RegionSpec(name=rc.get("name") or "region", ppm_window=(lo, hi),
                          sites=sites, spectrometer_mhz=STATE["sf"],
                          t_ref=(float(rc["shift_T"])
                                 if rc.get("shift_T") is not None else None))
        win = [sp.window(lo, hi) for sp in specs]
        m = RegionModel(spec, [w.temperature for w in win], [w.ppm for w in win],
                        [w.intensity for w in win])
        rows = m.auto_windows(margin)
        for row, sp in zip(rows, specs):
            # stay on the data, and keep enough points for a fit
            dlo, dhi = float(sp.ppm.min()), float(sp.ppm.max())
            row["lo"], row["hi"] = max(row["lo"], dlo), min(row["hi"], dhi)
            step = float(np.median(np.abs(np.diff(sp.ppm)))) or 1e-4
            if (row["hi"] - row["lo"]) / step < 24:
                c = 0.5 * (row["lo"] + row["hi"])
                row["lo"], row["hi"] = max(c - 12 * step, dlo), min(c + 12 * step, dhi)
            row["lo"], row["hi"] = round(row["lo"], 4), round(row["hi"], 4)
        return self._json({"windows": rows, "margin": margin,
                           "union": [min(r["lo"] for r in rows),
                                     max(r["hi"] for r in rows)]})

    def api_detect_j(self):
        """Guess each site's multiplicity, by majority vote over the tabs.

        Near coalescence a multiplet is collapsed and its noise ripples can
        read as a spurious pattern, so no single tab can be trusted -- and
        "whichever tab shows the most lines" actively prefers the bad ones.
        The tabs that genuinely resolve the multiplet (the slow-exchange end,
        and the fast-exchange end where J survives) all agree, so the answer
        that appears most often is the right one.
        """
        cfg = json.loads(self._body() or b"{}")
        specs = STATE.get("proc")
        if not specs:
            return self._err("no workbook loaded")
        sf = STATE["sf"]
        mults = cfg.get("multiplicities") or []
        out = []
        for si, c in enumerate(cfg.get("shifts") or []):
            pattern = []
            if si < len(mults) and mults[si]:
                try:
                    pattern = parse_multiplicity(mults[si])
                except ValueError as exc:
                    out.append({"couplings": [], "error": str(exc)})
                    continue
            # a compound pattern (dd, dt, ...) has unequal spacings; measuring
            # those from the peak list is not a job for a heuristic
            expect = n_lines(pattern) if len(pattern) == 1 else None

            # Verdicts are weighed only against the tabs that could actually
            # see the signal.  A multiplet is resolved at the slow-exchange
            # end and there may be only one or two such tabs; demanding a
            # fraction of *all* tabs confuses "how many tabs resolve this"
            # with "how sure are we", and throws away a unanimous answer.
            verdicts, weak = [], 0
            for sp in specs:
                try:
                    r = detect_multiplet(sp, float(c), sf, expect_lines=expect)
                except Exception:
                    continue
                if r["couplings"]:
                    verdicts.append((len(r["peaks"]),
                                     round(float(r["couplings"][0]) * 2) / 2,
                                     float(r["couplings"][0]),
                                     float(sp.temperature)))
                elif r["peaks"]:
                    verdicts.append((1, 0.0, 0.0, float(sp.temperature)))
                else:
                    weak += 1                       # too weak to assess
            assessable = len(verdicts)

            base = {"of_tabs": len(specs), "assessable": assessable,
                    "pattern": mults[si] if si < len(mults) else ""}
            if assessable == 0:
                out.append(dict(base, couplings=[], n_lines=1, singlet=False,
                                votes=0, from_T=None,
                                reason="the signal is too weak in every tab "
                                       "to measure a splitting"))
                continue

            # The evidence is asymmetric.  Seeing a resolved, evenly
            # spaced splitting is strong: exchange can collapse a doublet
            # into one line, but it can never split a singlet into one.  So a
            # splitting seen in a couple of tabs outranks "one line" seen in
            # many -- those many are just the tabs near coalescence.
            split = {}
            singles = []
            for n, jkey, j, T in verdicts:
                if n > 1:
                    split.setdefault((n, jkey), []).append((j, T))
                else:
                    singles.append(T)

            need = (1 if pattern
                    else max(2, int(np.ceil(0.25 * assessable))))
            best = (max(split.items(),
                        key=lambda kv: (len(kv[1]), -min(t for _, t in kv[1])))
                    if split else None)

            if best and len(best[1]) >= need:
                (n, _), members = best
                jm = round(float(np.median([j for j, _ in members])), 2)
                out.append(dict(base, couplings=[jm] * (n - 1), n_lines=n,
                                votes=len(members),
                                from_T=min(t for _, t in members)))
            elif singles:
                out.append(dict(base, couplings=[], n_lines=1, singlet=True,
                                votes=len(singles), from_T=min(singles),
                                reason="a single line wherever this signal is "
                                       "resolved"))
            else:
                got = len(best[1]) if best else 0
                out.append(dict(base, couplings=[], n_lines=1, singlet=False,
                                votes=got, needed=need, from_T=None,
                                reason=f"a splitting appeared in only {got} of "
                                       f"the {assessable} tabs that resolve "
                                       f"this signal, which is not enough to "
                                       f"trust"))
        return self._json({"sites": out})

    def api_summary(self):
        """Re-render the text report when the user switches units."""
        cfg = json.loads(self._body() or b"{}")
        j = JOBS.get(cfg.get("job"))
        if not j or j.get("status") != "done":
            return self._err("no finished fit")
        u = get_units(cfg.get("units"))
        # (fit, thermometry, 1/T2 sensitivity) per region.  The units were
        # passed in the place of the sensitivity, so the request failed and
        # the text report stayed in the units of the fit.
        return self._json({"summaries": [summarise(f, tmc, u, r2s)
                                         for f, tmc, r2s in j.get("fits", [])],
                           "energy": u.energy, "entropy": u.entropy})

    def api_open(self):
        """Open a file this server wrote with the system's default viewer
        (Preview on a Mac, whatever is registered elsewhere)."""
        import platform
        cfg = json.loads(self._body() or b"{}")
        path = os.path.abspath(os.path.expanduser(str(cfg.get("path") or "")))
        if path not in STATE.get("written", set()):
            return self._err("not a file written by this session")
        if not os.path.isfile(path):
            return self._err("the file is no longer there; make the figure again")
        try:
            if platform.system() == "Darwin":
                subprocess.Popen(["open", path])
            elif platform.system() == "Windows":
                os.startfile(path)                          # noqa: S606
            else:
                subprocess.Popen(["xdg-open", path])
        except Exception as exc:                            # noqa: BLE001
            return self._err(f"could not open it: {exc}")
        return self._json({"ok": True})

    def api_figure(self):
        """A publication stack of fitted spectra: one column per region,
        chosen temperatures bottom to top.  Optional: ``font``, the size of
        the text in points; ``formats``, the file types to write (one file
        each; PNG when none is named); ``spectrum`` and ``fit``, the
        thickness of those two lines in points, and ``color``, the colour of
        the fit; ``unit``, "C" to write the temperatures in degrees Celsius
        (kelvin when absent); ``width_in``, the width of the figure in inches
        (3.3 when absent); a column with ``merge``, a list of regions, in place of
        ``region`` draws those on one axis (``all`` true: the list is every
        region, and one that was not fitted is left out without a word); and,
        on a region or merged column,
        ``xlim`` (the two limits of its ppm axis) and ``tick`` (the distance
        between ticks).  ``box`` (figspec, figwidth, figname: the figure box
        as the page shows it) is put into the session file named by
        ``session`` (its folder ``dir`` and the time ``saved`` it carries),
        and ``box_saved`` in the answer says whether it was."""
        import base64
        cfg = json.loads(self._body() or b"{}")
        # the fits of the job when it has finished; without one (a session
        # opened and not fitted again, or a fit that failed) a column brings
        # the fitted curves the page holds for its region, which are those
        # the session was saved with
        j = JOBS.get(cfg.get("job")) or {}
        if j.get("status") == "running":
            return self._err("the fit is still running: make the figure when it has finished")
        fits_by_name = {f.model.spec.name: f for f, *_ in j.get("fits") or []}
        columns, skipped, from_saved = [], [], False
        for col in cfg.get("columns") or []:
            if col.get("labels"):
                columns.append({"labels": [float(t) for t in col["labels"]],
                                "decimals": (None if col.get("decimals") is None
                                             else int(col["decimals"]))})
                continue
            temps = [float(t) for t in col.get("temps") or []]
            hide = [bool(v) for v in (col.get("hide") or [False] * len(temps))]
            look = {"temps": temps, "hide": hide,
                    "xlim": col.get("xlim"), "tick": col.get("tick")}
            # one region, or the several of a merged column
            found = []
            for part in (col.get("merge") or [col]):
                f = fits_by_name.get(part.get("region"))
                if f is not None:
                    found.append({"fit": f})
                    continue
                try:
                    curves = [{"T": float(c["T"]), "ppm": [float(v) for v in c["ppm"]],
                               "data": [float(v) for v in c["data"]],
                               "fit": [float(v) for v in c["fit"]]}
                              for c in part.get("curves") or []]
                except (KeyError, TypeError, ValueError):
                    return self._err("the curves sent for the figure could not be read")
                curves = [c for c in curves
                          if len(c["ppm"]) >= 2 and len(c["ppm"]) == len(c["data"]) == len(c["fit"])]
                if not curves:
                    # a merge line without regions takes those that were
                    # fitted: another one is not missing from it
                    if not col.get("all"):
                        skipped.append(str(part.get("region")))
                    continue
                from_saved = True
                found.append({"name": str(part.get("region")), "curves": curves})
            if not found:
                continue
            if col.get("merge"):
                # the processed spectra the regions were cut from: what the
                # axis shows outside the merged regions is drawn from them
                spectra = [{"T": float(sp.temperature), "ppm": sp.ppm, "data": sp.intensity}
                           for sp in STATE.get("proc") or []
                           if any(abs(float(sp.temperature) - t) <= 0.3 for t in temps)]
                columns.append(dict(look, merge=found, spectra=spectra))
            else:
                columns.append(dict(look, **found[0]))
        if not any("labels" not in c for c in columns):
            return self._err("no column names a fitted region: fit the regions, or open a "
                             "session that was saved with its results")
        outdir = os.path.abspath(os.path.expanduser(cfg.get("outdir") or "coalescent_results"))
        os.makedirs(outdir, exist_ok=True)
        try:
            made = write_stack_figure(columns, outdir, cfg.get("name"),
                                      cfg.get("width_in"),
                                      font=cfg.get("font"), formats=cfg.get("formats"),
                                      spectrum=cfg.get("spectrum"), fit=cfg.get("fit"),
                                      color=cfg.get("color"), unit=cfg.get("unit"))
        except ValueError as exc:                       # an option the figure cannot take
            return self._err(str(exc))
        missing = made["missing"]
        STATE.setdefault("written", set()).update(made["files"])
        png = base64.b64encode(made["png"]).decode("ascii")
        # one list of missing temperatures per region drawn, a merged column
        # counting one for each of its regions
        drawn = [src for c in columns if "labels" not in c for src in (c.get("merge") or [c])]
        gone = [f"{src.get('name') or src['fit'].model.spec.name} {t:g} K"
                for src, lost in zip(drawn, missing)
                for t in lost] + [f"region {r}" for r in skipped]
        # what the figure box holds goes into the session file the page works
        # on (the one it opened, or last saved), so that the file reopens
        # with it; the page says so, or says what to do when it could not be
        own = cfg.get("session") or {}
        kept = keep_figure_box(own.get("dir"), own.get("saved"), cfg.get("box") or {})
        return self._json({"file": made["files"][0], "files": made["files"],
                           "png": png, "missing": gone, "from_saved": from_saved,
                           "box_saved": kept})

    def api_save(self):
        cfg = json.loads(self._body() or b"{}")
        jid, outdir = cfg.get("job"), cfg.get("outdir")
        units = get_units(cfg.get("units"))
        j = JOBS.get(jid)
        if not j or j.get("status") != "done":
            return self._err("no finished fit to save")
        outdir = os.path.abspath(os.path.expanduser(outdir or "coalescent_results"))
        os.makedirs(outdir, exist_ok=True)
        open(os.path.join(outdir, "summary.txt"), "w").close()
        client = cfg.get("client") or {}
        line = client.get("eyW") or "global"
        # the page's kills, by region: the figures show what the page shows
        kills = {r.get("name"): (r.get("killed") or [], r.get("killed_vh") or [])
                 for r in client.get("regions") or []}
        sigma_T = (float(client.get("tr") or 0), float(client.get("ts") or 0))
        # the temperatures on the page's Eyring and van 't Hoff lines, region
        # by region: kills, revivals and forced points made since the fit
        shown = client.get("shown") or {}
        for fit, tmc, r2s in j.get("fits", []):
            kd, kv = kills.get(fit.model.spec.name, ([], []))
            sh = shown.get(fit.model.spec.name) or {}
            pay = write_outputs(fit, outdir, tmc, units, line=line,
                                killed=kd, killed_vh=kv, sigma_T=sigma_T, r2sens=r2s,
                                shown=sh.get("ey"), shown_vh=sh.get("vh"))
            # the text report of every region, with the budget the figures quote
            with open(os.path.join(outdir, "summary.txt"), "a") as fh:
                fh.write(summarise(fit, tmc, units, r2s) + "\n\n"
                         + budgets_text(pay, units) + "\n\n")
        fits_by_name = {f.model.spec.name: f for f, *_ in j.get("fits", [])}
        for L in j.get("links", []):
            try:
                pay = write_group_outputs(L, fits_by_name, outdir, units, line=line,
                                          kills=kills, sigma_T=sigma_T, shown=shown or None)
                # the group's text report after the regions', as the command
                # line writes it: without it summary.txt held the regions only
                with open(os.path.join(outdir, "summary.txt"), "a") as fh:
                    fh.write(group_summary(L, pay, units) + "\n\n")
            except Exception:                            # noqa: BLE001
                traceback.print_exc()
        with open(os.path.join(outdir, "all_results.json"), "w") as fh:
            json_write(j["results"], fh, indent=2)
        # The session: everything needed to come back to this point except
        # the spectra themselves, which it identifies by name and content.
        session = build_session(STATE.get("source"), STATE.get("pre_cfg"),
                                cfg.get("client") or {}, j["results"],
                                j.get("linked") or [])
        write_session(outdir, session)
        # the time the session carries tells the page which file is its own:
        # a figure made later puts the figure box into that file
        return self._json({"outdir": outdir, "units": units.energy,
                           "saved": session["saved"],
                           "files": sorted(os.listdir(outdir))})

    def api_config(self):
        """A command-line configuration, turned into a session the page can
        open: the spectra it names are looked up (next to the examples, in
        the repository, in the working directory, then by Spotlight), its
        preprocessing and regions are translated, and an ``align_ppm`` becomes
        the page's per-spectrum offsets.  No results: the user presses Fit."""
        body = json.loads(self._body() or b"{}")
        name = str(body.get("name") or "configuration")
        try:
            cfg = parse_config(body.get("text") or "", name.lower().endswith((".yaml", ".yml")))
        except (ValueError, json.JSONDecodeError) as exc:
            return self._err(f"{name}: {exc}")
        root = ROOT_DIR
        found = resolve_source(cfg["excel"], [os.path.join(root, "examples"), TUTORIALS,
                                              root, os.getcwd()])
        offsets = {}
        pp, tc = cfg["preprocess"], cfg["temperature"]
        if found is not None and pp.get("align_ppm") not in (None, ""):
            try:
                if found[0] == "csv":
                    specs, _ = load_csv_series(
                        [(p, open(p, encoding="utf-8", errors="replace").read())
                         for p in found[1]], tc.get("unit", "K"))
                else:
                    specs = load_workbook(found[1], tc["regex"], tc["unit"], tc.get("map"),
                                          tc.get("sheets"), tc.get("header"))
                offsets = alignment_offsets(specs, float(pp["align_ppm"]),
                                            float(pp.get("align_search_ppm", 0.05)))
            except Exception:                                  # noqa: BLE001
                offsets = {}
        spectra, pre, client = from_config(cfg, found, cfg.get("units") or "kcal",
                                           None, offsets)
        sess = build_session(spectra, pre, client, [])
        sess["from_config"] = name
        if found is None:
            return self._json({"needs_files": True, "names": [str(cfg["excel"])],
                               "session": sess})
        return self._json({"session": sess})

    def api_session_spectra(self):
        """Load the spectra a session refers to, from disk."""
        cfg = json.loads(self._body() or b"{}")
        src = cfg.get("spectra") or {}
        if src.get("kind") == "csv" and src.get("files"):
            names = [f["name"] for f in src["files"]]
            hashes = [f.get("sha1") for f in src["files"]]
            folder = src.get("folder")
            if not (folder and all(os.path.isfile(os.path.join(folder, n))
                                   for n in names)):
                folder = _find_folder(names, hashes)
            if not folder:
                return self._json({"needs_files": True, "names": names})
            files = [(n, open(os.path.join(folder, n), encoding="utf-8",
                              errors="replace").read()) for n in names]
            try:
                specs, _ = load_csv_series(files, src.get("unit", "K"))
            except ValueError as exc:
                return self._err(exc)
            STATE.update(raw=specs, proc=specs,
                         file=f"{os.path.basename(folder)} ({len(specs)} CSV files)",
                         r2_ref=None, sigma=None, aligned=False)
            STATE["source"] = dict(src, folder=folder)
            return self._json({
                "file": STATE["file"], "folder": folder,
                "sheets": [{"sheet": sp.sheet, "T": float(sp.temperature),
                            "n": int(sp.ppm.size),
                            "ppm_min": float(sp.ppm.min()),
                            "ppm_max": float(sp.ppm.max()),
                            "step": float(np.median(np.diff(sp.ppm)))}
                           for sp in specs],
                "traces": trace_payload(specs)})
        if src.get("kind") == "xlsx":
            path = src.get("path")
            if not (path and os.path.isfile(path)):
                found = _find_folder([src.get("name", "")], [src.get("sha1")])
                path = os.path.join(found, src["name"]) if found else None
            if not path:
                return self._json({"needs_files": True, "names": [src.get("name")]})
            try:
                raw = load_workbook(path, header=None)
            except Exception:
                try:
                    raw = load_workbook(path, header=0)
                except Exception as exc:
                    return self._err(f"could not read the workbook: {exc}")
            STATE.update(raw=raw, proc=raw, file=src["name"], r2_ref=None,
                         sigma=None, aligned=False)
            STATE["source"] = dict(src, path=path)
            return self._json({
                "file": src["name"], "folder": os.path.dirname(path),
                "sheets": [{"sheet": sp.sheet, "T": float(sp.temperature),
                            "n": int(sp.ppm.size),
                            "ppm_min": float(sp.ppm.min()),
                            "ppm_max": float(sp.ppm.max()),
                            "step": float(np.median(np.diff(sp.ppm)))}
                           for sp in raw],
                "traces": trace_payload(raw)})
        return self._err("the session does not say where its spectra are")


def _ping(port, timeout=0.8):
    """True if *our* app is already answering on this port."""
    try:
        with urllib.request.urlopen(
                f"http://127.0.0.1:{port}/api/ping", timeout=timeout) as r:
            return json.loads(r.read().decode()).get("app") == APP_ID
    except Exception:
        return False


def stop(port=8765):
    """Ask a running instance to shut down."""
    if not _ping(port):
        print(f"Nothing of ours is listening on port {port}.")
        return 1
    try:
        urllib.request.urlopen(
            urllib.request.Request(f"http://127.0.0.1:{port}/api/shutdown",
                                   method="POST"), timeout=2).read()
    except Exception:
        pass                                   # the server dies mid-reply
    print(f"Stopped the instance on port {port}.")
    return 0


def serve(port=8765, open_browser=True, max_tries=20):
    srv = None
    for p in range(port, port + max_tries):
        try:
            srv = ThreadingHTTPServer(("127.0.0.1", p), Handler)
            port = p
            break
        except OSError as exc:
            if exc.errno not in (48, 98, 10048):        # address in use
                raise
            if _ping(p):
                url = f"http://127.0.0.1:{p}/"
                print(f"This app is already running at {url} — opening that "
                      f"instead of starting a second copy.", flush=True)
                print(f"To stop it:  python coalescent.py --stop --port {p}",
                      flush=True)
                if open_browser:
                    webbrowser.open(url)
                return 0
            print(f"port {p} is taken by something else, trying {p + 1} ...",
                  flush=True)
    if srv is None:
        print(f"Could not find a free port between {port} and "
              f"{port + max_tries - 1}.")
        return 1

    url = f"http://127.0.0.1:{port}/"
    print(f"VT-NMR analysis GUI running at {url}", flush=True)
    print("Press Ctrl+C to stop.", flush=True)
    if open_browser:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    finally:
        srv.server_close()
        tmp = STATE.get("tmpfile")
        if tmp and os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass
    return 0
