#!/usr/bin/env python3
"""
Activation parameters from variable-temperature NMR lineshapes.

    python coalescent.py fit config.json                 # full analysis
    python coalescent.py fit config.json --inspect       # just list tabs + stack plot
    python coalescent.py fit --example > config.json     # write a starter config

The workbook holds one tab per temperature, column A = chemical shift (ppm),
column B = intensity.  See README.md.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

from coalescent.config import EXAMPLE, build_region, load_config
from coalescent.session import json_write, resolve_source
from coalescent.fitting import fit_region, r2_sensitivity, temperature_uncertainty
from coalescent.report import budgets_text, plot_stack, summarise, write_outputs
from coalescent.units import get as get_units
from coalescent.spectra import (align_to_reference, als_baseline, estimate_noise,
                          load_csv_series, load_workbook, measure_reference_r2,
                          normalise, reference_r2_detail)
from coalescent.spectra import VTSpectrum


def preprocess(specs, pp):
    if pp.get("align_ppm") is not None:
        specs = align_to_reference(specs, float(pp["align_ppm"]),
                                   float(pp.get("align_search_ppm", 0.05)))
    if pp.get("baseline_als"):
        specs = [VTSpectrum(s.sheet, s.temperature, s.ppm,
                            s.intensity - als_baseline(
                                s.intensity, float(pp.get("als_lambda", 1e5)),
                                float(pp.get("als_p", 0.001))))
                 for s in specs]
    if pp.get("normalise"):
        specs = [normalise(s, pp["normalise"]) for s in specs]
    return specs


def main(argv=None):
    ap = argparse.ArgumentParser(prog="coalescent.py fit", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", nargs="?", help="JSON (or YAML) configuration")
    ap.add_argument("--outdir", default="coalescent_results")
    ap.add_argument("--inspect", action="store_true",
                    help="list tabs and write a stack plot, then stop")
    ap.add_argument("--example", action="store_true",
                    help="print a starter configuration and stop")
    ap.add_argument("--units", choices=["kcal", "kJ"],
                    help="override the units in the config "
                         "(kcal/mol + cal/mol/K, or kJ/mol + J/mol/K)")
    ap.add_argument("--verbose", action="store_true",
                    help="show optimiser iterations")
    args = ap.parse_args(argv)

    if args.example:
        print(json.dumps(EXAMPLE, indent=2))
        return 0
    if not args.config:
        ap.error("give a config file, or --example")

    cfg = load_config(args.config)
    units = get_units(args.units or cfg.get("units"))
    tc = cfg["temperature"]
    src = cfg["excel"]
    found = resolve_source(src)
    if found is None:
        raise SystemExit(f"no spectra found for {src!r}: give a workbook, a folder of "
                         "CSV files, a glob, or one file of a CSV series (at least two)")
    if found[0] == "csv":
        paths = found[1]
        specs, names = load_csv_series(
            [(p, open(p).read()) for p in paths], tc["unit"])
        specs_source = found
        uniq = sorted({n for n in names if n})
        if len(uniq) > 1:
            print(f"WARNING: these files do not all share a sample name "
                  f"({', '.join(uniq)}) -- check that they are one series")
        print(f"{len(specs)} CSV files read from {src}")
    else:
        specs = load_workbook(found[1], tc["regex"], tc["unit"],
                              tc.get("map"), tc.get("sheets"), tc.get("header"))
        specs_source = found
        print(f"{len(specs)} tabs read from {found[1]}")
    for s in specs:
        print(f"   {s.sheet:<24} {s.temperature:8.2f} K   "
              f"{s.ppm.min():.3f}-{s.ppm.max():.3f} ppm, {s.ppm.size} points, "
              f"step {np.median(np.diff(s.ppm)):.5f} ppm")

    aligned = cfg["preprocess"].get("align_ppm") not in (None, "")
    specs = preprocess(specs, cfg["preprocess"])
    os.makedirs(args.outdir, exist_ok=True)
    windows = [r["ppm_window"] for r in cfg["regions"]]
    plot_stack(specs, os.path.join(args.outdir, "stack.png"), windows)
    print(f"\nstack plot -> {os.path.join(args.outdir, 'stack.png')}")
    if args.inspect:
        return 0

    rp = cfg["preprocess"].get("reference_peak_ppm")
    rm = cfg["preprocess"].get("reference_multiplicity")
    r2_ref = r2_detail = None
    if rp:
        wins = [rp] if np.isscalar(rp[0]) else list(rp)
        mult = ([rm] if isinstance(rm, str) or rm is None else list(rm))
        r2_detail = reference_r2_detail(specs, wins, None,
                                        float(cfg["spectrometer_MHz"]), mult)
        r2_ref = r2_detail["r2"]
        print(f"\nintrinsic 1/T2 from {len(r2_detail['windows'])} reference "
              "signal(s):")
        print("   " + "  ".join(f"{t.temperature:.0f}K:{r:.2f}"
                                for t, r in zip(specs, r2_ref)))

    nw = cfg["preprocess"].get("noise_window_ppm")
    sigma = np.array([estimate_noise(s, *nw) for s in specs]) if nw else None
    if sigma is not None:
        good = sigma[sigma > 0]
        fill = float(np.median(good)) if good.size else 1.0
        sigma = np.where(sigma > 0, sigma, fill)

    all_out = {}
    fitted = []                                   # (rc, spec, fit, tmc, r2s) for the session
    for rc in cfg["regions"]:
        # If an alignment peak was given, referencing drift has already been
        # taken out and the per-tab shift offsets would only cost precision.
        # Without one, they are what keeps a fraction-of-a-linewidth drift
        # from wrecking the sharpest tabs.
        spec = build_region(rc, float(cfg["spectrometer_MHz"]),
                            fit_shift_offset=not aligned)
        if spec.r2_mode.startswith("reference"):
            if r2_ref is None:
                raise SystemExit(
                    f"region '{spec.name}' uses r2_mode='{spec.r2_mode}' but "
                    "preprocess.reference_peak_ppm is not set")
            spec.r2_fixed = r2_ref
        win = [s.window(*spec.ppm_window) for s in specs]
        print(f"\n=== fitting region '{spec.name}' "
              f"({win[0].ppm.size} points/tab) ===")
        fit = fit_region(spec, [w.temperature for w in win],
                         [w.ppm for w in win], [w.intensity for w in win],
                         sigma, verbose=args.verbose)

        te = cfg["temperature_error"]
        tmc = None
        if te.get("random_K") or te.get("systematic_K"):
            tmc = temperature_uncertainty(fit, float(te.get("random_K", 0)),
                                             float(te.get("systematic_K", 0)))

        # the 1/T2 sensitivity only when 1/T2 is imposed from a reference peak
        # (as the page does): a fitted 1/T2 carries its own error inside the
        # fit statistics already
        r2s = None
        if spec.r2_mode.startswith("reference"):
            frac = cfg.get("r2_error_frac")
            if frac is None and r2_detail is not None \
                    and r2_detail.get("spread") is not None:
                frac = float(np.median(r2_detail["spread"]))
            try:
                r2s = r2_sensitivity(fit, float(frac or 0.10))
            except Exception:
                pass
        all_out[spec.name] = write_outputs(fit, args.outdir, tmc, units, r2sens=r2s)
        text = (summarise(fit, tmc, units, r2s) + "\n\n"
                + budgets_text(all_out[spec.name], units))
        print("\n" + text)
        fitted.append((rc, spec, fit, tmc, r2s))
        with open(os.path.join(args.outdir, "summary.txt"), "a") as fh:
            fh.write(text + "\n\n")

    # ---- link groups: regions given the same "link" report on one process
    linked = []
    groups = {}
    for rc, spec, fit, tmc, r2s in fitted:
        g = str(rc.get("link") or "").strip()
        if g:
            groups.setdefault(g, []).append((spec.name, fit))
    if groups:
        from coalescent.fitting import link_regions
        from coalescent.report import group_summary, write_group_outputs
        from webapp.server import linked_payload
        te = cfg["temperature_error"]
        sr, ss = float(te.get("random_K") or 0), float(te.get("systematic_K") or 0)
        fits_by_name = {spec.name: fit for _rc, spec, fit, _t, _r in fitted}
        for g, members in groups.items():
            if len(members) < 2:
                print(f"\nlink group '{g}' has one region only; nothing to link")
                continue
            print(f"\n=== linking {' + '.join(n for n, _ in members)} as '{g}' ===")
            try:
                L = link_regions([f for _, f in members], [n for n, _ in members],
                                 group=g, sigma_T_random=sr, sigma_T_systematic=ss)
            except Exception as exc:                           # noqa: BLE001
                print(f"  link failed: {exc}")
                continue
            pay = write_group_outputs(L, fits_by_name, args.outdir, units, sigma_T=(sr, ss))
            all_out["group " + g] = pay
            text = group_summary(L, pay, units)
            print("\n" + text)
            with open(os.path.join(args.outdir, "summary.txt"), "a") as fh:
                fh.write(text + "\n\n")
            linked.append(linked_payload(L, cfg["regions"]))

    with open(os.path.join(args.outdir, "all_results.json"), "w") as fh:
        json_write(all_out, fh, indent=2)
    try:
        path = _write_session(cfg, specs_source, args.outdir, fitted, units, linked)
        print(f"\nsession -> {path}  (open it in the interface to see this analysis)")
    except Exception as exc:                                   # noqa: BLE001
        print(f"\n(no session file written: {exc})")
    print(f"\nwritten to {args.outdir}/  "
          f"(energies in {units.energy}, entropies in {units.entropy})")
    return 0


def _write_session(cfg, source, outdir, fitted, units, linked=()):
    """The same session file the interface saves, so a command-line analysis
    can be reopened in the page."""
    from coalescent.session import build_session, from_config, write_session
    from webapp.server import result_payload                   # the page's result format
    spectra, pre, client = from_config(cfg, source, units.name, outdir,
                                       regions=[rc for rc, *_ in fitted])
    results = [result_payload(fit, spec, tmc, units.name, r2s) for _rc, spec, fit, tmc, r2s in fitted]
    return write_session(outdir, build_session(spectra, pre, client, results, linked))
