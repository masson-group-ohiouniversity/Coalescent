#!/usr/bin/env python3
"""Ring inversion: mutual exchange of two coupled, diastereotopic protons.

This workbook exists to exercise the Liouville-space engine, and it is built
so that the classical engine must fail on one region and succeed on another
*from the same rate constant*:

  region AB   H_a / H_b of a CH2, 3.55 / 3.30 ppm, geminal J = 12.5 Hz.
              Ring inversion swaps the two protons -- MUTUAL exchange between
              coupled partners.  At fast exchange they become equivalent and
              the 12.5 Hz splitting must vanish entirely.  A passive-J model
              keeps it and cannot fit the hot tabs at all.

  region Me   two methyl singlets, 1.10 / 0.95 ppm, no coupling.  Ordinary
              two-site exchange, which the classical engine handles exactly.

Both regions are generated from ONE k(T), so the two must return the same
activation parameters.  Region Me therefore acts as the built-in control: if
the Liouville fit of AB disagrees with the classical fit of Me, the engine is
wrong, not the data.

    dH! = 12.65 kcal/mol      dS! = -2.50 cal/mol/K
    dG!(298.15 K) = 13.40 kcal/mol
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))       # import coalescent from the repository root

import numpy as np
import pandas as pd

from coalescent.lineshape import Site, spectrum as classical
from coalescent.model import delta_g, eyring_k
import coalescent.liouville as LV

DH_KCAL, DS_CAL = 12.65, -2.50
DH, DS = DH_KCAL * 4.184, DS_CAL * 4.184        # kJ/mol, J/mol/K
SF = 400.13

AB_A, AB_B, J_AB = 3.550, 3.300, 12.5           # 1H each, geminal
ME_A, ME_B = 1.100, 0.950                       # 3H each
TMS, CHCL3 = 0.000, 7.260

TEMPS = np.arange(250.0, 351.0, 10.0)          # 11 tabs
PPM = np.arange(-0.30, 7.7001, 0.0005)


def lorentz(ppm, centre, r2):
    hw = r2 / (2 * np.pi)
    f = (ppm - centre) * SF
    return (SF / np.pi) * hw / (f ** 2 + hw ** 2)


def build(path=os.path.join(HERE, "MutualExchange_VT.xlsx"), seed=7, snr=600):
    rng = np.random.default_rng(seed)
    clean, meta = [], []
    for T in TEMPS:
        k = float(eyring_k(T, DH, DS))
        r2 = max(1.9 - 0.004 * (T - 250.0) + 0.10 * rng.standard_normal(), 1.0)
        drift = 7.0e-5 * (T - 298.15)

        y = np.zeros_like(PPM)

        # --- AB, mutual exchange, Liouville ---------------------------------
        dA, dB = AB_A + drift, AB_B - drift
        c = 0.5 * (dA + dB)
        f = (PPM - c) * SF
        sysx, pops, procs = LV.mutual_pair((dA - c) * SF, (dB - c) * SF, J_AB)
        y += 2.0 * LV.spectrum(f, sysx, pops, procs, k, r2) * 2.0 * SF

        # --- Me, ordinary two-site, classical -------------------------------
        dA, dB = ME_A + 0.5 * drift, ME_B - 0.5 * drift
        c = 0.5 * (dA + dB)
        f = (PPM - c) * SF
        y += 6.0 * classical(f, [Site("A", (dA - c) * SF, .5, r2),
                                 Site("B", (dB - c) * SF, .5, r2)],
                             k) * 2.0 * SF

        y += 0.7 * lorentz(PPM, TMS, r2 * 0.9)
        y += 1.1 * lorentz(PPM, CHCL3, r2 * 1.15)

        y = np.real(np.exp(1j * np.radians(1.8)) * (y + 0j))
        y *= 298.15 / T
        clean.append(y)
        meta.append((T, k, r2))

    scale = max(float(np.max(a)) for a in clean)
    frames = {}
    for (T, k, r2), y in zip(meta, clean):
        y = y / scale
        y = y + 0.004 * np.cos(0.5 * PPM + 1.1) + 0.0010 * PPM
        y = y + rng.normal(0, 1.0 / snr, PPM.size)
        frames[f"{T:.0f} K"] = pd.DataFrame(
            {"ppm": PPM + rng.normal(0, 0.0005), "intensity": y})

    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)

    ks = np.array([m[1] for m in meta])
    kc_ab = np.pi * abs(AB_A - AB_B) * SF / np.sqrt(2)
    kc_me = np.pi * abs(ME_A - ME_B) * SF / np.sqrt(2)
    print(f"wrote {path}")
    print(f"  {len(frames)} tabs, {TEMPS[0]:.0f}-{TEMPS[-1]:.0f} K, "
          f"{PPM.size} points each")
    print(f"  AB  {AB_A}/{AB_B} ppm, J = {J_AB} Hz, MUTUAL exchange")
    print(f"      dnu = {abs(AB_A-AB_B)*SF:.0f} Hz  k_c = {kc_ab:.0f} s^-1  "
          f"~{np.interp(kc_ab, ks, TEMPS):.0f} K")
    print(f"  Me  {ME_A}/{ME_B} ppm, singlets, ordinary two-site")
    print(f"      dnu = {abs(ME_A-ME_B)*SF:.0f} Hz  k_c = {kc_me:.0f} s^-1  "
          f"~{np.interp(kc_me, ks, TEMPS):.0f} K")
    print(f"  reference  TMS 0.000, CHCl3 {CHCL3}")
    print(f"  truth  dH! = {DH_KCAL:.2f} kcal/mol   dS! = {DS_CAL:.2f} "
          f"cal/mol/K   dG!(298.15) = "
          f"{delta_g(298.15, DH, DS)/4.184:.3f} kcal/mol")
    print(f"  k spans {ks[0]:.3g} to {ks[-1]:.4g} s^-1")
    return path


if __name__ == "__main__":
    build()
