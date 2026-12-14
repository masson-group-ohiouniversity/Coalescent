#!/usr/bin/env python3
"""Two singlets, A <=> B, with populations that shift with temperature.

Built to exercise the uneven-population path and the van 't Hoff analysis
together, on the simplest possible spectrum: two singlets, like the DMF
amide rotation, but no longer 1:1.

    A : B  =  55 : 45  at the lowest temperature (250 K)
    A : B  =  40 : 60  at the highest    (350 K)

Those two ratios fix the ground-state thermodynamics exactly, so the numbers
below are derived rather than chosen:

    K = p_B / p_A ,   ln K = -dH0/(RT) + dS0/R

B is the higher-enthalpy, higher-entropy state, so it is minor when cold and
major when hot -- an entropy-driven equilibrium that crosses over inside the
temperature range, which is what makes it a real test: the populations
invert, so a fit that quietly locks them at 1:1, or gets the sign of dH0
wrong, cannot hide.

The barrier is chosen to put coalescence near the middle of the series.
Because the populations are uneven, the two directions have different
barriers, related by dG!(B->A) = dG!(A->B) - dG0; the fit reports the
forward one and should recover the reverse by detailed balance.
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

SF = 400.13
TEMPS = np.arange(250.0, 351.0, 10.0)          # 11 tabs
PPM = np.arange(-0.30, 8.5001, 0.0005)

# ---- ground state: solved from the two ratios you asked for --------------
T_LO, T_HI = TEMPS[0], TEMPS[-1]
K_LO, K_HI = 45.0 / 55.0, 60.0 / 40.0
R_KCAL = 1.98720425e-3                          # kcal/mol/K
_slope = (np.log(K_HI) - np.log(K_LO)) / (1.0 / T_HI - 1.0 / T_LO)
DH0_KCAL = -R_KCAL * _slope                                     # kcal/mol
DS0_CAL = (np.log(K_LO) + DH0_KCAL / (R_KCAL * T_LO)) * R_KCAL * 1000.0
DH0, DS0 = DH0_KCAL * 4.184, DS0_CAL * 4.184    # kJ/mol, J/mol/K

# ---- barrier: coalescence near the middle of the series ------------------
DH_ACT_KCAL, DS_ACT_CAL = 13.64, -2.00
DH_ACT, DS_ACT = DH_ACT_KCAL * 4.184, DS_ACT_CAL * 4.184

A_PPM, B_PPM = 3.000, 2.700                     # the exchanging singlets
FORMYL, TMS, WATER = 7.950, 0.000, 3.330        # non-exchanging


def populations(T):
    """p_A, p_B from van 't Hoff.  K = p_B/p_A."""
    K = np.exp(-DH0_KCAL / (R_KCAL * T) + DS0_CAL / 1000.0 / R_KCAL)
    pA = 1.0 / (1.0 + K)
    return pA, 1.0 - pA


def lorentz(ppm, centre, r2):
    hw = r2 / (2 * np.pi)
    f = (ppm - centre) * SF
    return (SF / np.pi) * hw / (f ** 2 + hw ** 2)


def build(path=os.path.join(HERE, "VantHoff_VT.xlsx"), seed=23, snr=500):
    rng = np.random.default_rng(seed)
    clean, meta = [], []
    for T in TEMPS:
        pA, pB = populations(T)
        k = float(eyring_k(T, DH_ACT, DS_ACT))     # k(A->B)
        r2 = max(2.0 - 0.0035 * (T - 250.0) + 0.10 * rng.standard_normal(), 1.1)
        drift = 6.0e-5 * (T - 298.15)

        dA, dB = A_PPM + drift, B_PPM - drift
        c = 0.5 * (dA + dB)
        f = (PPM - c) * SF
        y = 3.0 * spectrum(f, [Site("A", (dA - c) * SF, pA, r2),
                               Site("B", (dB - c) * SF, pB, r2)],
                           k) * 2.0 * SF
        y += 1.0 * lorentz(PPM, FORMYL, r2 * 1.05)
        y += 0.8 * lorentz(PPM, TMS, r2 * 0.9)
        y += 0.5 * lorentz(PPM, WATER, r2 * 1.6)

        y = np.real(np.exp(1j * np.radians(2.0)) * (y + 0j))
        y *= 298.15 / T
        clean.append(y)
        meta.append((T, k, r2, pA, pB))

    scale = max(float(np.max(a)) for a in clean)
    frames = {}
    for (T, k, r2, pA, pB), y in zip(meta, clean):
        y = y / scale
        y = y + 0.004 * np.cos(0.45 * PPM + 0.7) + 0.0009 * PPM
        y = y + rng.normal(0, 1.0 / snr, PPM.size)
        frames[f"{T:.0f} K"] = pd.DataFrame(
            {"ppm": PPM + rng.normal(0, 0.0005), "intensity": y})

    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)

    ks = np.array([m[1] for m in meta])
    kc = np.pi * abs(A_PPM - B_PPM) * SF / np.sqrt(2)
    print(f"wrote {path}")
    print(f"  {len(frames)} tabs, {TEMPS[0]:.0f}-{TEMPS[-1]:.0f} K, "
          f"{PPM.size} points each")
    print(f"  exchanging singlets  A {A_PPM:.3f}   B {B_PPM:.3f} ppm  "
          f"(dnu = {abs(A_PPM-B_PPM)*SF:.0f} Hz)")
    print(f"  non-exchanging       formyl {FORMYL}, TMS {TMS}, water {WATER}")
    print()
    print("  GROUND STATE (van 't Hoff, K = p_B/p_A)")
    print(f"    dH0 = {DH0_KCAL:+.4f} kcal/mol   dS0 = {DS0_CAL:+.4f} cal/mol/K")
    print(f"    dG0(298.15 K) = {DH0_KCAL - 298.15*DS0_CAL/1000:+.4f} kcal/mol")
    print()
    print("  BARRIER (Eyring, forward A->B)")
    print(f"    dH! = {DH_ACT_KCAL:.2f} kcal/mol   dS! = {DS_ACT_CAL:.2f} cal/mol/K")
    print(f"    dG!(298.15 K) = {delta_g(298.15, DH_ACT, DS_ACT)/4.184:.3f} kcal/mol")
    print(f"    coalescence k_c ~ {kc:.0f} s^-1  near "
          f"{np.interp(kc, ks, TEMPS):.0f} K;  k spans {ks[0]:.2f}-{ks[-1]:.0f}")
    print()
    print(f"  {'T':>6} {'p_A':>7} {'p_B':>7} {'A:B':>9} {'K':>7} {'k(A->B)':>9}")
    for (T, k, r2, pA, pB) in meta:
        print(f"  {T:6.0f} {pA:7.4f} {pB:7.4f} "
              f"{100*pA:5.1f}:{100*pB:<4.1f} {pB/pA:7.4f} {k:9.2f}")
    return path


if __name__ == "__main__":
    build()
