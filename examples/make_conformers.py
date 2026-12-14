#!/usr/bin/env python3
"""Two interconverting conformers, each giving two signals.

    conformer A :  singlet 4.20 ppm (4H)   doublet 1.40 ppm (6H, J = 6.8 Hz)
    conformer B :  singlet 3.60 ppm (4H)   doublet 1.30 ppm (6H, J = 6.8 Hz)

Equal populations, so A and B are equally weighted at every temperature.

The point of this file: **both signal pairs are generated from the same single
rate constant k(T)**, because they report on one and the same conformational
process.  Fitting the singlets (3.6 / 4.2 ppm) and fitting the doublets
(1.3 / 1.4 ppm) must therefore return the same activation parameters, and any
disagreement beyond the quoted errors is a defect in the analysis rather than
in the data.

That is a genuine test rather than a trivial one, because the two pairs look
nothing alike and coalesce at very different temperatures:

    singlets   dnu = 240 Hz  ->  k_c = 533 s^-1  ->  coalescence ~327 K
    doublets   dnu =  40 Hz  ->  k_c =  89 s^-1  ->  coalescence ~305 K

so the two regions draw their information from different parts of the
temperature series and are broadened by the exchange to very different
degrees at any given tab.
"""

from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))       # import coalescent from the repository root

import numpy as np
import pandas as pd

from coalescent.lineshape import Site, spectrum
from coalescent.model import delta_g, eyring_k
from coalescent.units import KCAL

# ------------------------------------------------------------------ truth
DH_ACT = 64.85         # kJ/mol   (= 15.50 kcal/mol)
DS_ACT = 4.184         # J/mol/K  (= 1.00 cal/mol/K)
SF = 400.13            # MHz

SING_A, SING_B = 4.200, 3.600          # 4H each conformer
DOUB_A, DOUB_B = 1.400, 1.300          # 6H each conformer
J_HZ = 6.8                             # methyl doublet, same in both

TMS = 0.000                            # non-exchanging -> reference peak
TOL_CH3 = 2.090                        # toluene-d8 residual
TOL_AR = 7.050

TEMPS = np.arange(260.0, 351.0, 10.0)          # 10 tabs
PPM = np.arange(-0.30, 7.6001, 0.0005)


def lorentz_ppm(ppm, centre, r2, sf=SF):
    """Absorption Lorentzian, unit integral with respect to ppm."""
    hw = r2 / (2 * np.pi)
    f = (ppm - centre) * sf
    return (sf / np.pi) * hw / (f ** 2 + hw ** 2)


def exchange_ppm(ppm, dA, dB, r2, k, sf=SF, couplings=None):
    """Two-site exchange pair, unit integral with respect to ppm.

    ``couplings`` are passive J values (Hz) shared by both sites -- the
    coupling partner is not itself site-exchanging and its spin state
    survives the jump, so the multiplet structure is carried through.
    """
    cpl = list(couplings or [])
    centre = 0.5 * (dA + dB)
    f = (ppm - centre) * sf
    y = spectrum(f, [Site("A", (dA - centre) * sf, 0.5, r2, cpl),
                     Site("B", (dB - centre) * sf, 0.5, r2, cpl)], k)
    return y * 2.0 * sf


def build(path=os.path.join(HERE, "Conformers_VT.xlsx"), seed=11, snr=450):
    rng = np.random.default_rng(seed)
    clean, meta = [], []

    for T in TEMPS:
        k = float(eyring_k(T, DH_ACT, DS_ACT))       # ONE rate for both pairs
        r2 = max(2.2 - 0.003 * (T - 260.0) + 0.12 * rng.standard_normal(), 1.3)

        drift = 8.0e-5 * (T - 298.15)                # gentle, common to all
        y = 4.0 * exchange_ppm(PPM, SING_A + drift, SING_B - drift, r2, k)
        y += 6.0 * exchange_ppm(PPM, DOUB_A + 0.4 * drift,
                                DOUB_B - 0.4 * drift, r2, k, couplings=[J_HZ])
        y += 0.6 * lorentz_ppm(PPM, TMS, r2 * 0.85)
        y += 2.0 * lorentz_ppm(PPM, TOL_CH3, r2 * 1.1)
        y += 1.2 * lorentz_ppm(PPM, TOL_AR, r2 * 1.3)

        y = np.real(np.exp(1j * np.radians(2.2)) * (y + 0j))     # phase error
        y *= 298.15 / T                                          # Boltzmann
        clean.append(y)
        meta.append((T, k, r2))

    scale = max(float(np.max(a)) for a in clean)
    frames = {}
    for (T, k, r2), y in zip(meta, clean):
        y = y / scale
        y = y + 0.005 * np.cos(0.6 * PPM + 0.9) + 0.0012 * PPM   # baseline
        y = y + rng.normal(0, 1.0 / snr, PPM.size)
        ppm_tab = PPM + rng.normal(0, 0.0006)        # referencing drift
        frames[f"{T:.0f} K"] = pd.DataFrame({"ppm": ppm_tab, "intensity": y})

    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)

    ks = np.array([m[1] for m in meta])
    kc_s = np.pi * abs(SING_A - SING_B) * SF / np.sqrt(2)
    kc_d = np.pi * abs(DOUB_A - DOUB_B) * SF / np.sqrt(2)
    print(f"wrote {path}")
    print(f"  {len(frames)} tabs, {TEMPS[0]:.0f}-{TEMPS[-1]:.0f} K in 10 K "
          f"steps, {PPM.size} points each ({PPM[0]:.2f} to {PPM[-1]:.2f} ppm)")
    print()
    print("  conformer A   singlet 4.200 ppm (4H)   doublet 1.400 ppm "
          f"(6H, J = {J_HZ} Hz)")
    print("  conformer B   singlet 3.600 ppm (4H)   doublet 1.300 ppm "
          f"(6H, J = {J_HZ} Hz)")
    print("  populations   1 : 1 at every temperature")
    print(f"  reference     TMS at 0.000 ppm (non-exchanging)")
    print(f"  also present  toluene-d8 residual at {TOL_CH3} and {TOL_AR} ppm")
    print()
    print("  BOTH pairs were generated from the same k(T), so the two regions")
    print("  must return the same activation parameters:")
    print(f"    dH! = {KCAL.fe(DH_ACT)} kcal/mol   "
          f"dS! = {KCAL.fs(DS_ACT)} cal/mol/K")
    print(f"    dG!(298.15 K) = {KCAL.fe(delta_g(298.15, DH_ACT, DS_ACT))} "
          f"kcal/mol")
    print()
    print(f"    singlets  dnu = {abs(SING_A-SING_B)*SF:5.1f} Hz  "
          f"k_c = {kc_s:5.0f} s^-1  coalescence ~"
          f"{np.interp(kc_s, ks, TEMPS):.0f} K")
    print(f"    doublets  dnu = {abs(DOUB_A-DOUB_B)*SF:5.1f} Hz  "
          f"k_c = {kc_d:5.0f} s^-1  coalescence ~"
          f"{np.interp(kc_d, ks, TEMPS):.0f} K")
    print(f"    k spans {ks[0]:.2f} to {ks[-1]:.0f} s^-1")
    return path


if __name__ == "__main__":
    build()
