#!/usr/bin/env python3
"""Make the figures shown in the manual, from the example workbooks.

    python tools/make_doc_figures.py

Fits the DMF, conformer and synthetic examples with their configs and
writes to webapp/static/docs/: the publication stack figures, and the
Eyring, free-energy, fits, van 't Hoff and population plots the program
saves after a fit.  The images are downscaled to 1600 px wide for the
page; the originals are 600 dpi.  Rerun after a change that alters the
figures, then `python tools/build_docs.py`.
"""
from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "examples"))

import coalescent                                                   # noqa: E402  caps BLAS threads
import numpy as np                                            # noqa: E402
from PIL import Image                                         # noqa: E402

from coalescent.config import build_region, load_config             # noqa: E402
from coalescent.fitting import fit_region, r2_sensitivity           # noqa: E402
from coalescent.report import plot_stack_figure, write_outputs      # noqa: E402
from coalescent.spectra import (estimate_noise, load_workbook,      # noqa: E402
                          reference_r2_detail)
from coalescent.units import get as get_units                       # noqa: E402
from coalescent import cli                                               # noqa: E402

OUT = os.path.join(ROOT, "webapp", "static", "docs")
EX = os.path.join(ROOT, "examples")


def fit_config(cfg_name, units):
    cfg = load_config(os.path.join(EX, cfg_name))
    tc = cfg["temperature"]
    specs = load_workbook(cfg["excel"], tc["regex"], tc["unit"], tc.get("map"),
                          tc.get("sheets"), tc.get("header"))
    aligned = cfg["preprocess"].get("align_ppm") not in (None, "")
    specs = cli.preprocess(specs, cfg["preprocess"])
    rp = cfg["preprocess"].get("reference_peak_ppm")
    r2_ref = det = None
    if rp:
        wins = [rp] if np.isscalar(rp[0]) else list(rp)
        det = reference_r2_detail(specs, wins, None, float(cfg["spectrometer_MHz"]),
                                  [None] * len(wins))
        r2_ref = det["r2"]
    nw = cfg["preprocess"].get("noise_window_ppm")
    sigma = np.array([estimate_noise(s, *nw) for s in specs]) if nw else None
    fits, sens = {}, {}
    for rc in cfg["regions"]:
        spec = build_region(rc, float(cfg["spectrometer_MHz"]), fit_shift_offset=not aligned)
        if spec.r2_mode.startswith("reference"):
            spec.r2_fixed = r2_ref
        win = [s.window(*spec.ppm_window) for s in specs]
        fits[spec.name] = fit_region(spec, [w.temperature for w in win], [w.ppm for w in win],
                                     [w.intensity for w in win], sigma, verbose=False)
        # the 1/T2 sensitivity, as the command line computes it: it is a row
        # of the error budget the figures quote
        sens[spec.name] = None
        if spec.r2_mode.startswith("reference"):
            frac = cfg.get("r2_error_frac")
            if frac is None and det is not None and det.get("spread") is not None:
                frac = float(np.median(det["spread"]))
            sens[spec.name] = r2_sensitivity(fits[spec.name], float(frac or 0.10))
    return fits, sens, get_units(units)


def shrink(src, dst, width=1600):
    im = Image.open(src)
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    im.save(dst, optimize=True)
    print(f"  {os.path.relpath(dst, ROOT)}  {im.width}x{im.height}  {os.path.getsize(dst) // 1024} kB")


def main():
    os.makedirs(OUT, exist_ok=True)
    for name in ("make_dmf", "make_conformers", "make_synthetic"):
        __import__(name).build()
    tmp = tempfile.mkdtemp(prefix="coalescent_docfig_")

    print("DMF")
    fits, sens, u = fit_config("config_dmf.json", "kcal")
    f = fits["NCH3 rotation"]
    write_outputs(f, tmp, None, u, r2sens=sens["NCH3 rotation"])
    plot_stack_figure([{"fit": f, "temps": [350, 370, 390, 400, 410, 420, 440],
                        "hide": [False] * 7}], os.path.join(tmp, "dmf_stack.png"), 3.3)
    for src, dst in (("dmf_stack.png", "dmf_stack.png"),
                     ("NCH3_rotation_eyring.png", "dmf_eyring.png"),
                     ("NCH3_rotation_free_energy.png", "dmf_free_energy.png"),
                     ("NCH3_rotation_fits.png", "dmf_fits.png")):
        shrink(os.path.join(tmp, src), os.path.join(OUT, dst))

    print("conformers")
    fits, _, u = fit_config("config_conformers.json", "kcal")
    # near coalescence the singlets' envelope is broad and low, so a trace
    # scaled to its own maximum is mostly noise; show the clean temperatures
    T = [260, 280, 300, 350]
    plot_stack_figure([{"labels": T},
                       {"fit": fits["singlets 4.2-3.6"], "temps": T, "hide": [True] * len(T)},
                       {"fit": fits["doublets 1.4-1.3"], "temps": T, "hide": [True] * len(T)}],
                      os.path.join(tmp, "conformers_stack.png"), 3.3)
    shrink(os.path.join(tmp, "conformers_stack.png"), os.path.join(OUT, "conformers_stack.png"))

    print("synthetic")
    fits, sens, u = fit_config("config_synthetic.json", "kJ")
    f = fits["region_B"]
    write_outputs(f, tmp, None, u, r2sens=sens["region_B"])
    for src, dst in (("region_B_vanthoff.png", "synthetic_vanthoff.png"),
                     ("region_B_populations.png", "synthetic_populations.png"),
                     ("region_B_eyring.png", "synthetic_eyring.png")):
        shrink(os.path.join(tmp, src), os.path.join(OUT, dst))
    shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
