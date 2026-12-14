#!/usr/bin/env python3
"""End-to-end: can the pipeline recover the barrier from mutual exchange?

Region AB is mutual exchange between coupled partners; region Me is ordinary
two-site exchange driven by the SAME k(T).  Fitting AB with the classical
engine must fail; fitting it in "mutual" mode must agree with Me.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from coalescent.spectra import load_workbook, estimate_noise
from coalescent.model import RegionSpec, SiteSpec
from coalescent.fitting import fit_region

DH_TRUE, DS_TRUE = 12.65, -2.50            # kcal/mol, cal/mol/K
KJ, JK = 4.184, 4.184

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WB = os.path.join(ROOT, "examples", "MutualExchange_VT.xlsx")
if not os.path.exists(WB):                     # build the test workbook on first use
    sys.path.insert(0, os.path.join(ROOT, "examples"))
    import make_mutual
    make_mutual.build(WB)
specs = load_workbook(WB)
temps = np.array([s.temperature for s in specs])
print(f"{len(specs)} tabs, {temps.min():.0f}-{temps.max():.0f} K\n")


def run(name, window, sites, mode, J=None):
    win = [s.window(*window) for s in specs]
    ppm = [w.ppm for w in win]
    y = [w.intensity for w in win]
    sig = [estimate_noise(s, 5.5, 6.8) for s in specs]
    spec = RegionSpec(name=name, ppm_window=window, sites=sites,
                      spectrometer_mhz=400.13, population_model="equal",
                      r2_mode="per_temperature", baseline_order=1,
                      exchange_mode=mode, j_matrix=J)
    import time as _t
    _t0 = _t.time()
    fit = fit_region(spec, temps, ppm, y, sigma=sig, verbose=False,
                     max_nfev=1500)
    _dt = _t.time() - _t0
    e = fit.eyring_global or fit.eyring_linear
    dH, dS = e.dH / KJ, e.dS / JK
    edH, edS = e.dH_err / KJ, e.dS_err / JK
    dG = e.dG_298 / KJ
    used = int(fit.used_mask.sum())
    mis = fit.diagnostics.get("max_misfit", float("nan"))
    print(f"  {name:24s} dH! = {dH:7.2f} +- {edH:5.2f}   "
          f"dS! = {dS:7.2f} +- {edS:5.2f}   dG!(298) = {dG:7.3f}   "
          f"{used:2d}/{len(temps)} tabs   misfit {mis:5.1f}   {_dt:5.1f}s")
    return dH, dS, dG


AB = [SiteSpec("Ha", 3.550), SiteSpec("Hb", 3.300)]
ME = [SiteSpec("MeA", 1.100), SiteSpec("MeB", 0.950)]
Jab = [[0.0, 12.5], [0.0, 0.0]]

print("truth                  dH! =   12.65            dS! =   -2.50"
      "            dG!(298) =  13.395\n")
print("region AB (mutual exchange of coupled partners):")
run("AB classical", (3.15, 3.70), AB, "classical")
run("AB classical +passive J", (3.15, 3.70),
    [SiteSpec("Ha", 3.550, couplings=[12.5]),
     SiteSpec("Hb", 3.300, couplings=[12.5])], "classical")
run("AB mutual (Liouville)", (3.15, 3.70), AB, "mutual", Jab)
print("\nregion Me (ordinary two-site, same k(T)) -- the control:")
run("Me classical", (0.82, 1.24), ME, "classical")
