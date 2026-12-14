#!/usr/bin/env python3
"""Two concurrent exchange processes with different barriers.

Four singlets A, B, C, D.  Two independent kinetic events act on them:

    process 1  (dG! = 16.0 kcal/mol)   swaps A <-> B  and  C <-> D
    process 2  (dG! = 17.0 kcal/mol)   swaps A <-> C  and  B <-> D

Think amide rotation plus a ring flip, or two conformational equilibria.
Process 1 is faster, so as the temperature rises the A/B and C/D pairs
coalesce first (four lines -> two), then process 2 merges what is left (two
-> one).  The exchange matrix is X = k1 X1 + k2 X2, and the analysis must
return TWO Eyring lines from one region.

The A-B and C-D separations are 40 Hz and the AB-CD separation is 200 Hz, so
the two coalescences are well apart in temperature and each process has a
range where it is the one being measured.
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))       # import coalescent from the repository root

import numpy as np
import pandas as pd

from coalescent.lineshape import Site, spectrum, process_exchange_matrix
from coalescent.model import delta_g, eyring_k

SF = 400.13
TEMPS = np.arange(250.0, 401.0, 10.0)          # 16 tabs
PPM = np.arange(-0.30, 8.5001, 0.0005)

# dG!(298.15) = 16.00 and 17.00 kcal/mol exactly, via chosen dH!/dS!
DH1_KCAL, DS1_CAL = 15.00, -3.354
DH2_KCAL, DS2_CAL = 16.50, -1.677
DH1, DS1 = DH1_KCAL * 4.184, DS1_CAL * 4.184
DH2, DS2 = DH2_KCAL * 4.184, DS2_CAL * 4.184

SHIFTS = {"A": 3.600, "B": 3.500, "C": 3.100, "D": 3.000}
PAIRS1 = [(0, 1), (2, 3)]        # A<->B, C<->D
PAIRS2 = [(0, 2), (1, 3)]        # A<->C, B<->D
POPS = np.array([0.25, 0.25, 0.25, 0.25])
FORMYL, TMS = 7.950, 0.000


def lorentz(ppm, centre, r2):
    hw = r2 / (2 * np.pi)
    f = (ppm - centre) * SF
    return (SF / np.pi) * hw / (f ** 2 + hw ** 2)


def build(path=os.path.join(HERE, "TwoProcess_VT.xlsx"), seed=31, snr=500):
    rng = np.random.default_rng(seed)
    labels = list(SHIFTS)
    clean, meta = [], []
    for T in TEMPS:
        k1 = float(eyring_k(T, DH1, DS1))
        k2 = float(eyring_k(T, DH2, DS2))
        r2 = max(2.0 - 0.003 * (T - 250.0) + 0.10 * rng.standard_normal(), 1.1)
        drift = 5.0e-5 * (T - 298.15)
        d = np.array([SHIFTS[l] for l in labels]) + drift * np.array([1, 1, -1, -1])
        c = float(d.mean())
        f = (PPM - c) * SF
        X = (process_exchange_matrix(k1, POPS, PAIRS1)
             + process_exchange_matrix(k2, POPS, PAIRS2))
        sites = [Site(l, (d[i] - c) * SF, POPS[i], r2) for i, l in enumerate(labels)]
        y = 4.0 * spectrum(f, sites, k1, exchange_matrix=X) * 2.0 * SF
        y += 1.0 * lorentz(PPM, FORMYL, r2 * 1.05)
        y += 0.8 * lorentz(PPM, TMS, r2 * 0.9)
        y = np.real(np.exp(1j * np.radians(1.5)) * (y + 0j))
        y *= 298.15 / T
        clean.append(y); meta.append((T, k1, k2, r2))

    scale = max(float(np.max(a)) for a in clean)
    frames = {}
    for (T, k1, k2, r2), y in zip(meta, clean):
        y = y / scale
        y = y + 0.004 * np.cos(0.45 * PPM + 0.7) + 0.0009 * PPM
        y = y + rng.normal(0, 1.0 / snr, PPM.size)
        frames[f"{T:.0f} K"] = pd.DataFrame(
            {"ppm": PPM + rng.normal(0, 0.0005), "intensity": y})
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)

    kc1 = np.pi * 40.0 / np.sqrt(2)
    kc2 = np.pi * 200.0 / np.sqrt(2)
    k1s = np.array([m[1] for m in meta]); k2s = np.array([m[2] for m in meta])
    print(f"wrote {path}: {len(frames)} tabs, {TEMPS[0]:.0f}-{TEMPS[-1]:.0f} K")
    print(f"  sites  A {SHIFTS['A']}  B {SHIFTS['B']}  C {SHIFTS['C']}  D {SHIFTS['D']} ppm, equal populations")
    print(f"  process 1  A<->B, C<->D   dH!={DH1_KCAL:.2f} dS!={DS1_CAL:+.3f}  "
          f"dG!(298)={delta_g(298.15, DH1, DS1)/4.184:.3f}   k_c~{kc1:.0f} near "
          f"{np.interp(kc1, k1s, TEMPS):.0f} K")
    print(f"  process 2  A<->C, B<->D   dH!={DH2_KCAL:.2f} dS!={DS2_CAL:+.3f}  "
          f"dG!(298)={delta_g(298.15, DH2, DS2)/4.184:.3f}   k_c~{kc2:.0f} near "
          f"{np.interp(kc2, k2s, TEMPS):.0f} K")
    print(f"\n  {'T':>5} {'k1':>9} {'k2':>9}")
    for T, k1, k2, _ in meta:
        print(f"  {T:5.0f} {k1:9.2f} {k2:9.2f}")
    return path


if __name__ == "__main__":
    build()
