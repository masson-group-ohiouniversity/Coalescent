#!/usr/bin/env python3
"""Two conformers of one coupled spin system, exchanging without swapping.

Built to exercise the "conformers" engine and to show where the classical
one stops being enough:

  region AB   H_a / H_b, coupled (geminal-sized J), at their own shifts in
              each conformer.  In conformer 1 they are STRONGLY coupled
              (Delta nu = 24 Hz, J = 13 Hz at 400 MHz), in conformer 2 weakly
              (Delta nu = 120 Hz, J = 12 Hz).  Rotation moves the molecule
              between the conformers; the nuclei keep their identity and the
              partner keeps its spin state, so a passive-J model is right in
              the first-order limit -- but conformer 1 is not first order.

  region Me   two methyl singlets, one per conformer, no coupling.  Ordinary
              two-site exchange with the same k(T) and the same populations:
              the built-in control.

    dH! = 13.00 kcal/mol   dS! = -3.00 cal/mol/K   (conformer 1 -> 2)
    dH0 = -0.60 kcal/mol   dS0 = -1.00 cal/mol/K   (K = p2 / p1)
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))       # import coalescent from the repository root

import numpy as np
import pandas as pd

from coalescent.lineshape import Site, spectrum as classical
from coalescent.model import delta_g, eyring_k, R_GAS
import coalescent.liouville as LV

DH_KCAL, DS_CAL = 13.00, -3.00
DH0_KCAL, DS0_CAL = -0.60, -1.00
DH, DS = DH_KCAL * 4.184, DS_CAL * 4.184
DH0, DS0 = DH0_KCAL * 4.184, DS0_CAL * 4.184
SF = 400.13

C1 = (3.500, 3.440, 13.0)          # H_a, H_b, J in conformer 1 (strongly coupled)
C2 = (3.850, 3.100, 12.0)          # ... in conformer 2 (140 Hz from conformer 1)
ME1, ME2 = 1.200, 0.900
TMS, CHCL3 = 0.000, 7.260
TEMPS = np.arange(250.0, 351.0, 10.0)
PPM = np.arange(-0.30, 7.7001, 0.0005)


def lorentz(ppm, centre, r2):
    hw = r2 / (2 * np.pi)
    f = (ppm - centre) * SF
    return (SF / np.pi) * hw / (f ** 2 + hw ** 2)


def build(path=os.path.join(HERE, "ConformersCoupled_VT.xlsx"), seed=11, snr=600, **over):
    """``over`` replaces any of the module constants (C1, C2, ME1, ME2,
    DH_KCAL, DS_CAL, DH0_KCAL, DS0_CAL) for a variant workbook."""
    g = globals()
    saved = {k: g[k] for k in over}
    g.update(over)
    g["DH"], g["DS"] = g["DH_KCAL"] * 4.184, g["DS_CAL"] * 4.184
    g["DH0"], g["DS0"] = g["DH0_KCAL"] * 4.184, g["DS0_CAL"] * 4.184
    try:
        return _build(path, seed, snr)
    finally:
        g.update(saved)
        g["DH"], g["DS"] = g["DH_KCAL"] * 4.184, g["DS_CAL"] * 4.184
        g["DH0"], g["DS0"] = g["DH0_KCAL"] * 4.184, g["DS0_CAL"] * 4.184


def _build(path, seed, snr):
    rng = np.random.default_rng(seed)
    clean, meta = [], []
    for T in TEMPS:
        k = float(eyring_k(T, DH, DS))
        K = float(np.exp(-(DH0 * 1000.0 - T * DS0) / (R_GAS * T)))
        p1 = 1.0 / (1.0 + K)
        r2 = max(1.9 - 0.004 * (T - 250.0) + 0.10 * rng.standard_normal(), 1.0)
        drift = 7.0e-5 * (T - 298.15)
        y = np.zeros_like(PPM)

        # --- AB: two conformers, Liouville ---------------------------------
        a1, b1, j1 = C1[0] + drift, C1[1] + drift, C1[2]
        a2, b2, j2 = C2[0] - drift, C2[1] - drift, C2[2]
        c = 0.25 * (a1 + b1 + a2 + b2)
        f = (PPM - c) * SF
        sysx, pops, procs = LV.two_configurations(
            [(a1 - c) * SF, (b1 - c) * SF], [(a2 - c) * SF, (b2 - c) * SF],
            [[0.0, j1], [0.0, 0.0]], [[0.0, j2], [0.0, 0.0]], pop_a=p1)
        y += 2.0 * LV.spectrum(f, sysx, pops, procs, k, r2) * 2.0 * SF

        # --- Me: classical two-site with the same k and populations ----------
        dA, dB = ME1 + 0.5 * drift, ME2 - 0.5 * drift
        c = 0.5 * (dA + dB)
        f = (PPM - c) * SF
        y += 6.0 * classical(f, [Site("A", (dA - c) * SF, p1, r2),
                                 Site("B", (dB - c) * SF, 1.0 - p1, r2)],
                             k) * 2.0 * SF

        y += 0.7 * lorentz(PPM, TMS, r2 * 0.9)
        y += 1.1 * lorentz(PPM, CHCL3, r2 * 1.15)
        y = np.real(np.exp(1j * np.radians(1.8)) * (y + 0j))
        y *= 298.15 / T
        clean.append(y)
        meta.append((T, k, r2, p1))

    scale = max(float(np.max(a)) for a in clean)
    frames = {}
    for (T, k, r2, p1), y in zip(meta, clean):
        y = y / scale
        y = y + 0.004 * np.cos(0.5 * PPM + 1.1) + 0.0010 * PPM
        y = y + rng.normal(0, 1.0 / snr, PPM.size)
        frames[f"{T:.0f} K"] = pd.DataFrame(
            {"ppm": PPM + rng.normal(0, 0.0005), "intensity": y})
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)
    print(f"wrote {path}: {len(frames)} tabs, {TEMPS[0]:.0f}-{TEMPS[-1]:.0f} K")
    print(f"  AB  conformer 1 {C1[0]}/{C1[1]} ppm J={C1[2]} Hz (dnu {abs(C1[0]-C1[1])*SF:.0f} Hz: strongly coupled)")
    print(f"      conformer 2 {C2[0]}/{C2[1]} ppm J={C2[2]} Hz (dnu {abs(C2[0]-C2[1])*SF:.0f} Hz)")
    print(f"  Me  {ME1}/{ME2} ppm singlets, classical control")
    print(f"  truth  dH! = {DH_KCAL:.2f}  dS! = {DS_CAL:.2f}  dG!(298.15) = "
          f"{delta_g(298.15, DH, DS)/4.184:.3f}   dH0 = {DH0_KCAL:.2f}  dS0 = {DS0_CAL:.2f}")
    print(f"  p1 runs {meta[0][3]:.3f} -> {meta[-1][3]:.3f}")
    return path


if __name__ == "__main__":
    build()
    # a second, harder case: both conformers strongly coupled, the minor
    # conformer becoming the major one as the temperature rises
    build(os.path.join(HERE, "ConformersCoupled2_VT.xlsx"), seed=23,
          C1=(3.470, 3.420, 14.0), C2=(3.680, 3.610, 13.5),
          ME1=1.250, ME2=0.850,
          DH_KCAL=14.20, DS_CAL=-5.00, DH0_KCAL=0.45, DS0_CAL=1.20)
