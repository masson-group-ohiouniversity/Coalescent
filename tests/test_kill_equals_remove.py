#!/usr/bin/env python3
"""Killing a spectrum must be the same as removing it from the input.

Each case is analysed twice from the same configuration:

  (a) every spectrum loaded, some of them killed;
  (b) those spectra taken out of the data before anything else is done.

Everything the analysis reports for the retained spectra has to be identical
-- not close: (a) is the same computation as (b), so the numbers are compared
with ``==``.  The killed spectra must still come back with a rate and a fitted
line of their own, for display.

    python tests/test_kill_equals_remove.py              # every case
    python tests/test_kill_equals_remove.py tutorial_02  # the cases whose name contains this
    python tests/test_kill_equals_remove.py reference    # the reference-linewidth check alone

Exit status 0 when every case agrees.
"""
from __future__ import annotations

import os
import sys
import time

# the matrices here are small: threaded linear algebra only gets in its own way
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np                                                      # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from coalescent.cli import preprocess                                   # noqa: E402
from coalescent.config import build_region, load_config                 # noqa: E402
from coalescent.fitting import (fit_region, link_regions, r2_sensitivity,  # noqa: E402
                                temperature_uncertainty)
from coalescent.report import summarise                                 # noqa: E402
from coalescent.session import resolve_source                           # noqa: E402
from coalescent.spectra import estimate_noise, load_workbook, reference_r2_detail  # noqa: E402

# (configuration, which spectra to kill, counted from the cold end; negative = from the hot end)
CASES = [
    ("tutorials/tutorial_02.json", [0, 1]),      # 1/T2 fitted per spectrum, the two coldest
    ("tutorials/tutorial_02.json", [3, -1]),     # one in the middle and the hottest
    ("tutorials/tutorial_01.json", [0]),         # 1/T2 from a reference signal
    ("tutorials/tutorial_04.json", [1, -2]),     # fitted populations (van 't Hoff)
    ("tutorials/tutorial_03.json", [0, 1]),      # two linked regions
    ("tutorials/tutorial_05.json", [0]),         # mutual exchange in a coupled spin system
    ("tutorials/tutorial_06.json", [0, -1]),     # two processes
]


def analyse(cfg, specs, kill_T):
    """The command line's own sequence on ``specs``; ``kill_T`` are killed."""
    sf = float(cfg["spectrometer_MHz"])
    pp = cfg["preprocess"]
    aligned = pp.get("align_ppm") not in (None, "")
    specs = preprocess(specs, pp)
    rp, rm = pp.get("reference_peak_ppm"), pp.get("reference_multiplicity")
    r2_ref = det = None
    if rp:
        wins = [rp] if np.isscalar(rp[0]) else list(rp)
        det = reference_r2_detail(specs, wins, None, sf,
                                  [rm] if isinstance(rm, str) or rm is None else list(rm))
        r2_ref = det["r2"]
    nw = pp.get("noise_window_ppm")
    sigma = np.array([estimate_noise(s, *nw) for s in specs]) if nw else None
    if sigma is not None:
        good = sigma[sigma > 0]
        sigma = np.where(sigma > 0, sigma, float(np.median(good)) if good.size else 1.0)
    te = cfg["temperature_error"]
    out = []
    for rc in cfg["regions"]:
        spec = build_region(rc, sf, fit_shift_offset=not aligned)
        if spec.r2_mode.startswith("reference"):
            spec.r2_fixed = r2_ref
        win = [s.window(*spec.ppm_window) for s in specs]
        fit = fit_region(spec, [w.temperature for w in win], [w.ppm for w in win],
                         [w.intensity for w in win], sigma, verbose=False, killed=list(kill_T))
        tmc = temperature_uncertainty(fit, float(te.get("random_K", 0)), float(te.get("systematic_K", 0)))
        r2s = None
        if spec.r2_mode.startswith("reference"):
            frac = cfg.get("r2_error_frac")
            if frac is None and det is not None and det.get("spread") is not None:
                frac = float(np.median(det["spread"]))
            r2s = r2_sensitivity(fit, float(frac or 0.10))
        out.append((rc, spec, fit, tmc, r2s))
    return out


class Diff:
    def __init__(self):
        self.bad = []
        self.n = 0

    def same(self, what, a, b):
        self.n += 1
        a, b = np.asarray(a), np.asarray(b)
        ok = a.shape == b.shape and (
            np.array_equal(a, b, equal_nan=True) if a.dtype.kind in "fc" else np.array_equal(a, b))
        if not ok:
            if a.shape == b.shape and a.dtype.kind in "fc":
                with np.errstate(invalid="ignore"):
                    d = float(np.nanmax(np.abs(a - b))) if a.size else 0.0
                self.bad.append(f"{what}: differ by up to {d:.3g}")
            else:
                self.bad.append(f"{what}: {a.tolist()!r:.80} vs {b.tolist()!r:.80}")


def eyring_same(D, tag, a, b):
    for f in ("dH", "dS", "dG_298", "dG_298_err", "T_best", "dG_best", "dG_best_err"):
        D.same(f"{tag}.{f}", getattr(a, f), getattr(b, f))
    D.same(f"{tag}.cov", a.cov, b.cov)


def compare(D, name, A, B, kept):
    """A: all spectra loaded, some killed.  B: the retained spectra alone."""
    D.same(f"{name}: parameter names", A.model.pnames, B.model.pnames)
    D.same(f"{name}: global fit parameters", A.theta_eyring, B.theta_eyring)
    D.same(f"{name}: tab-by-tab parameters", A.theta_independent, B.theta_independent)
    eyring_same(D, f"{name}: global Eyring", A.eyring_global, B.eyring_global)
    eyring_same(D, f"{name}: Eyring line", A.eyring_linear, B.eyring_linear)
    for f in ("k_per_T", "k_err", "k_err_data", "rmse", "used_mask", "constrained", "theta_independent_T"):
        D.same(f"{name}: {f}", np.asarray(getattr(A, f))[kept], getattr(B, f))
    D.same(f"{name}: spectra in the global fit", [kept.index(i) for i in A.model._Tidx], B.model._Tidx)
    for p, (pa, pb) in enumerate(zip(A.procs, B.procs)):
        for f in ("k", "k_err", "k_err_data", "k_err_post", "used", "constrained"):
            D.same(f"{name}: process {p + 1} {f}", np.asarray(pa[f])[kept], pb[f])
        eyring_same(D, f"{name}: process {p + 1} global Eyring", pa["eyring_global"], pb["eyring_global"])
        eyring_same(D, f"{name}: process {p + 1} Eyring line", pa["eyring_linear"], pb["eyring_linear"])
    D.same(f"{name}: number of processes", len(A.procs), len(B.procs))
    for lab, la, lb in (("van 't Hoff line", A.vant_hoff_linear, B.vant_hoff_linear),
                        ("global van 't Hoff", A.vant_hoff_global, B.vant_hoff_global)):
        D.same(f"{name}: {lab} count", len(la), len(lb))
        for va, vb in zip(la, lb):
            for f in ("dH", "dS", "dG_298", "dG_298_err"):
                D.same(f"{name}: {lab} {f}", getattr(va, f), getattr(vb, f))
            D.same(f"{name}: {lab} cov", va.cov, vb.cov)
            for f in ("lnK", "lnK_err", "used", "measured"):
                xa, xb = getattr(va, f, None), getattr(vb, f, None)
                if xa is None or xb is None:
                    D.same(f"{name}: {lab} {f} present", xa is None, xb is None)
                else:
                    D.same(f"{name}: {lab} {f}", np.asarray(xa)[kept], xb)
    if (A.eyring_reverse is None) != (B.eyring_reverse is None):
        D.bad.append(f"{name}: reverse barrier present in one only")
    elif A.eyring_reverse is not None:
        eyring_same(D, f"{name}: reverse barrier", A.eyring_reverse, B.eyring_reverse)
    da, db = A.diagnostics, B.diagnostics
    per_tab = ("misfit_ratio", "noise_from_residual")
    own = ("killed_temperatures_K", "temperatures_excluded_K")      # these name the killed spectra, by design
    for key in db:
        if key in own:
            continue
        if key in per_tab:
            D.same(f"{name}: diagnostics {key}", np.asarray(da[key], float)[kept], db[key])
        else:
            va, vb = da[key], db[key]
            if isinstance(vb, (list, tuple)) and vb and isinstance(vb[0], dict):
                D.same(f"{name}: diagnostics {key}", [sorted(x.items()) for x in va if x["T"] in set(B.theta_independent_T)],
                       [sorted(x.items()) for x in vb])
            else:
                D.same(f"{name}: diagnostics {key}", va, vb)
    excl_b = set(db.get("temperatures_excluded_K") or [])
    excl_a = set(da.get("temperatures_excluded_K") or []) - set(da["killed_temperatures_K"])
    D.same(f"{name}: other excluded temperatures", sorted(excl_a), sorted(excl_b))


def run_case(path, kill_idx):
    cfg = load_config(os.path.join(ROOT, path))
    tc = cfg["temperature"]
    found = resolve_source(cfg["excel"], (os.path.dirname(os.path.join(ROOT, path)),))
    specs = load_workbook(found[1], tc["regex"], tc["unit"], tc.get("map"), tc.get("sheets"), tc.get("header"))
    order = np.argsort([s.temperature for s in specs])
    dead = sorted(int(order[i]) for i in kill_idx)
    kill_T = [float(specs[i].temperature) for i in dead]
    kept = [i for i in range(len(specs)) if i not in dead]

    t0 = time.time()
    A = analyse(cfg, specs, kill_T)                              # loaded and killed
    B = analyse(cfg, [specs[i] for i in kept], [])               # not in the data
    D = Diff()
    for (rc, _, fa, tma, ra), (_, _, fb, tmb, rb) in zip(A, B):
        name = rc["name"]
        compare(D, name, fa, fb, kept)
        D.same(f"{name}: temperature propagation", sorted(tma.items()), sorted(tmb.items()))
        if (ra is None) != (rb is None):
            D.bad.append(f"{name}: 1/T2 sensitivity present in one only")
        elif ra is not None:
            for key in rb:
                if key in ("hi", "lo"):
                    for f in rb[key]:
                        va = np.asarray(ra[key][f])[kept] if f == "k_ratio" else ra[key][f]
                        D.same(f"{name}: 1/T2 sensitivity {key}.{f}", va, rb[key][f])
                else:
                    D.same(f"{name}: 1/T2 sensitivity {key}", ra[key], rb[key])
        # the summary: every line of (b) except its header is in (a) word for word
        la = summarise(fa, tma, cfg.get("units"), ra).splitlines()
        lb = summarise(fb, tmb, cfg.get("units"), rb).splitlines()
        missing = [x for x in lb if x not in la and " temperatures (" not in x and "K x" not in x
                   and "temperature range is only" not in x]
        D.n += 1
        if missing:
            D.bad.append(f"{name}: summary lines not reproduced: {missing[:3]}")
        # the killed spectra are still there to be looked at
        for i in dead:
            D.n += 1
            m, th, j = fa.tab(i)
            yfit, _ = m.predict(th, j)
            if not (np.isfinite(fa.k_per_T[i]) and fa.k_per_T[i] > 0 and np.all(np.isfinite(yfit))
                    and not fa.used_mask[i] and yfit.shape == np.asarray(m.y[j]).shape):
                D.bad.append(f"{name}: killed spectrum {specs[i].temperature:g} K has no usable fit of its own")
    groups = sorted({str(rc.get("link") or "").strip() for rc, *_ in A} - {""})
    for g in groups:
        ia = [n for n, (rc, *_) in enumerate(A) if str(rc.get("link") or "").strip() == g]
        if len(ia) < 2:
            continue
        La = link_regions([A[n][2] for n in ia], [A[n][1].name for n in ia], group=g)
        Lb = link_regions([B[n][2] for n in ia], [B[n][1].name for n in ia], group=g)
        eyring_same(D, f"link {g}: pooled Eyring", La.eyring, Lb.eyring)
        D.same(f"link {g}: flipped", La.flipped, Lb.flipped)
        if (La.vant_hoff is None) != (Lb.vant_hoff is None):
            D.bad.append(f"link {g}: pooled van 't Hoff present in one only")
        elif La.vant_hoff is not None:
            for f in ("dH", "dS", "dG_298"):
                D.same(f"link {g}: pooled van 't Hoff {f}", getattr(La.vant_hoff, f), getattr(Lb.vant_hoff, f))
        D.same(f"link {g}: rates used", La.k_fwd[La.used], Lb.k_fwd[Lb.used])
    g0 = A[0][2].eyring_global
    return D, time.time() - t0, kill_T, g0


def reference_case():
    """Several reference signals: the page's linewidth for the retained
    spectra must be the one the retained spectra alone give.

    With one reference signal 1/T2 is measured spectrum by spectrum.  With
    several, each signal's profile is normalised over the series before the
    consensus is taken, so a killed spectrum left in the series would still
    move the linewidth imposed on the others.
    """
    from coalescent.spectra import VTSpectrum
    from webapp.server import reference_without_killed

    rng = np.random.default_rng(7)
    sf, ppm = 400.0, np.linspace(-0.5, 8.5, 18001)
    temps = [300.0 + 10.0 * n for n in range(8)]
    specs = []
    for n, T in enumerate(temps):
        y = np.zeros_like(ppm)
        for centre, w0 in ((0.0, 0.9), (7.26, 1.4)):          # two singlets, widths in Hz
            w = w0 * (1.0 + 0.08 * n) * (1.0 + 0.05 * rng.standard_normal()) / sf
            y += (w / 2) ** 2 / ((ppm - centre) ** 2 + (w / 2) ** 2)
        specs.append(VTSpectrum(f"{T:g} K", T, ppm, y + 1e-3 * rng.standard_normal(ppm.size)))
    wins = [(-0.06, 0.06), (7.20, 7.32)]
    full = reference_r2_detail(specs, wins, None, sf, ["", ""])
    D = Diff()
    for dead in ([0, 1], [3], [2, 7]):
        kept = [i for i in range(len(specs)) if i not in dead]
        r2, spread = reference_without_killed(specs, [temps[i] for i in dead], full["r2"], full, sf, ["", ""])
        alone = reference_r2_detail([specs[i] for i in kept], wins, None, sf, ["", ""])
        D.same(f"killed {dead}: 1/T2 of the retained spectra", np.asarray(r2)[kept], alone["r2"])
        D.same(f"killed {dead}: spread of the reference signals", spread, alone["spread"])
        D.same(f"killed {dead}: 1/T2 of the killed spectra (whole series)", np.asarray(r2)[dead],
               np.asarray(full["r2"])[dead])
        D.n += 1
        if np.array_equal(np.asarray(full["r2"])[kept], alone["r2"]):
            D.bad.append(f"killed {dead}: the case does not test anything (the series does not matter here)")
    r2, spread = reference_without_killed(specs, [], full["r2"], full, sf, ["", ""])
    D.same("nothing killed: 1/T2 untouched", r2, full["r2"])
    one = reference_r2_detail(specs, [wins[0]], None, sf, [""])
    r2, spread = reference_without_killed(specs, [temps[0]], one["r2"], one, sf, [""])
    D.same("one reference signal: 1/T2 untouched", r2, one["r2"])
    return D


def main(argv):
    pick = argv[1:] or [""]
    cases = [c for c in CASES if any(p in c[0] for p in pick)]
    failed = 0
    if any(p in "reference" for p in pick):
        D = reference_case()
        if D.bad:
            failed += 1
            print(f"FAIL  several reference signals: {len(D.bad)} of {D.n} comparisons differ")
            for b in D.bad[:12]:
                print("        " + b)
        else:
            print(f"ok    several reference signals: {D.n} comparisons identical", flush=True)
    for path, kill_idx in cases:
        D, dt, kill_T, g0 = run_case(path, kill_idx)
        label = f"{os.path.basename(path)}  killed {', '.join(f'{t:g}' for t in kill_T)} K"
        if D.bad:
            failed += 1
            print(f"FAIL  {label}: {len(D.bad)} of {D.n} comparisons differ  ({dt:.0f} s)")
            for b in D.bad[:12]:
                print("        " + b)
        else:
            print(f"ok    {label}: {D.n} comparisons identical  "
                  f"(dH! = {g0.dH:.4f} kJ/mol, dS! = {g0.dS:.4f} J/mol/K; {dt:.0f} s)", flush=True)
    print("\nall cases agree" if not failed else f"\n{failed} case(s) FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
