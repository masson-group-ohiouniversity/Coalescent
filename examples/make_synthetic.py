#!/usr/bin/env python3
"""Build a synthetic multi-tab VT workbook with known activation parameters,
so the pipeline can be validated end to end before real data arrive."""

from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))       # import coalescent from the repository root

import numpy as np
import pandas as pd

from coalescent.lineshape import Site, spectrum
from coalescent.model import R_GAS, eyring_k

TRUTH = {
    # two equal singlets, degenerate exchange -> no ground-state thermodynamics
    "region_A": dict(dH=52.0, dS=-15.0),
    # coupled doublets whose populations shift with temperature: the same
    # spectra therefore carry dH0 / dS0 as well as the barrier
    "region_B": dict(dH=64.0, dS=10.0, dH0=5.0, dS0=10.0),
}


def build(path=os.path.join(HERE, "VT_synthetic.xlsx"), sf=400.13, seed=1, noise=0.004):
    rng = np.random.default_rng(seed)
    temps = np.arange(238.0, 339.0, 10.0)
    ppm = np.arange(0.50, 5.0005, 0.0005)
    frames = {}
    for T in temps:
        y = np.zeros_like(ppm)

        # --- region A: two equal singlets near 3.0 ppm, slight shift drift ---
        kA = eyring_k(T, TRUTH["region_A"]["dH"], TRUTH["region_A"]["dS"])
        dA = 3.10 + 1.2e-4 * (T - 288.0)
        dB = 2.86 - 0.8e-4 * (T - 288.0)
        f = (ppm - 0.5 * (dA + dB)) * sf
        r2 = 1.8 + 0.010 * (T - 238.0)
        y += 1.00 * spectrum(f, [Site("A", (dA - 0.5 * (dA + dB)) * sf, .5, r2),
                                 Site("B", (dB - 0.5 * (dA + dB)) * sf, .5, r2)],
                             kA)

        # --- region B: doublet <-> doublet, 70/30, J = 7 Hz, near 1.6 ppm ----
        kB = eyring_k(T, TRUTH["region_B"]["dH"], TRUTH["region_B"]["dS"])
        dC, dD = 1.72, 1.48
        f = (ppm - 0.5 * (dC + dD)) * sf
        # populations from van 't Hoff:  K = p_D / p_C = exp(-dG0 / RT)
        dG0 = TRUTH["region_B"]["dH0"] * 1000.0 - T * TRUTH["region_B"]["dS0"]
        K = np.exp(-dG0 / (R_GAS * T))
        pC, pD = 1.0 / (1.0 + K), K / (1.0 + K)
        y += 0.55 * spectrum(f, [Site("C", (dC - .5 * (dC + dD)) * sf, pC, 2.2, [7.0]),
                                 Site("D", (dD - .5 * (dC + dD)) * sf, pD, 2.6, [7.0])],
                             kB)

        # --- an unrelated, non-exchanging reference singlet at 4.60 ppm ------
        ref = 2.0 / (1 + ((ppm - 4.60) * sf / 1.2) ** 2)
        y += ref

        # realistic imperfections: gentle baseline roll, small phase error,
        # a scaling drift with T, and noise
        y = np.real(np.exp(1j * np.radians(2.5)) * (y + 0j))
        y = y * (1.0 + 0.15 * (T - 288.0) / 100.0)
        y += 0.010 * np.cos(1.1 * ppm) + 0.004 * ppm
        y += rng.normal(0, noise, ppm.size)
        frames[f"{T:.0f} K"] = pd.DataFrame({"ppm": ppm, "intensity": y})

    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)
    print(f"wrote {path}: {len(frames)} tabs, {ppm.size} points each")
    for r, v in TRUTH.items():
        line = f"  truth {r}: dH! = {v['dH']} kJ/mol, dS! = {v['dS']} J/mol/K"
        if "dH0" in v:
            line += f";  dH0 = {v['dH0']} kJ/mol, dS0 = {v['dS0']} J/mol/K"
        print(line)
    return path


if __name__ == "__main__":
    build()
