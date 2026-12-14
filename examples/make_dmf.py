#!/usr/bin/env python3
"""Synthetic variable-temperature 1H spectra of N,N-dimethylformamide.

Restricted rotation about the amide C-N bond exchanges the two N-methyl
groups.  The two rotamers are related by symmetry, so the populations are
exactly 1:1 and the two N-CH3 singlets coalesce -- the classic DNMR example.

Barrier used here (within the experimental range reported for DMF):

    dH! = 87.0 kJ/mol      dS! = +2.0 J/mol/K
    dG!(298.15 K) = 86.4 kJ/mol   (= 20.6 kcal/mol)

The spectra also contain the non-exchanging formyl CH singlet, residual
DMSO-d5, and water -- so the file exercises reference-peak selection, noise
weighting and window choice, not just the fit itself.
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

# ----------------------------------------------------------------- truth
DH_ACT = 87.0          # kJ/mol
DS_ACT = 2.0           # J/mol/K
SF = 400.13            # MHz, 1H

SHIFT_A = 2.970        # N-CH3 cis to the carbonyl oxygen
SHIFT_B = 2.880        # N-CH3 trans
D_SHIFT_DT_A = +1.1e-4   # ppm/K, gentle real drift
D_SHIFT_DT_B = -0.7e-4

FORMYL = 7.950         # CHO, does not exchange -> use to pin 1/T2
DMSO = 2.500           # residual DMSO-d5
WATER = 3.330          # water in DMSO-d6, broad

TEMPS = np.arange(350.0, 441.0, 10.0)      # 10 tabs, brackets coalescence
PPM = np.arange(2.00, 8.5001, 0.0005)      # 0.2 Hz digital resolution


def lorentz_ppm(ppm, centre, r2, sf=SF):
    """Absorption Lorentzian with unit integral *with respect to ppm*.

    r2 = 1/T2 in s^-1; FWHM in Hz is r2 / pi.
    """
    hw = r2 / (2 * np.pi)                       # HWHM in Hz
    f = (ppm - centre) * sf
    return (sf / np.pi) * hw / (f ** 2 + hw ** 2)


def exchange_ppm(ppm, dA, dB, r2, k, sf=SF):
    """Two-site exchange lineshape, also unit integral with respect to ppm.

    coalescent.lineshape.spectrum integrates to 0.5 over frequency in Hz, hence to
    0.5/sf over ppm; the factor 2*sf puts it on the same footing as
    lorentz_ppm so that peak areas are directly proportional to proton count.
    """
    centre = 0.5 * (dA + dB)
    f = (ppm - centre) * sf
    y = spectrum(f, [Site("A", (dA - centre) * sf, 0.5, r2),
                     Site("B", (dB - centre) * sf, 0.5, r2)], k)
    return y * 2.0 * sf


def build(path=os.path.join(HERE, "DMF_rotation_VT.xlsx"), seed=7, snr=400):
    rng = np.random.default_rng(seed)
    clean, meta = [], []

    for T in TEMPS:
        k = float(eyring_k(T, DH_ACT, DS_ACT))
        r2 = max(2.6 - 0.004 * (T - 350.0) + 0.15 * rng.standard_normal(), 1.4)
        dA = SHIFT_A + D_SHIFT_DT_A * (T - 298.15)
        dB = SHIFT_B + D_SHIFT_DT_B * (T - 298.15)

        y = 6.0 * exchange_ppm(PPM, dA, dB, r2, k)          # 2 x N-CH3, 6H
        y += 1.0 * lorentz_ppm(PPM, FORMYL, r2)             # CHO, 1H
        y += 0.7 * lorentz_ppm(PPM, DMSO, r2 * 1.1)         # residual DMSO-d5
        y += 1.6 * lorentz_ppm(PPM, WATER - 0.0016 * (T - 350.0), r2 * 6.0)

        y = np.real(np.exp(1j * np.radians(1.8)) * (y + 0j))   # phase error
        y *= 298.15 / T                                        # Boltzmann
        clean.append(y)
        meta.append((T, k, r2))

    scale = max(float(np.max(a)) for a in clean)               # common receiver
    noise = scale / snr
    frames = {}
    for (T, k, r2), y in zip(meta, clean):
        y = y / scale
        y = y + 0.004 * np.cos(0.8 * PPM + 0.4) + 0.0011 * PPM   # baseline
        y = y + rng.normal(0, noise / scale, PPM.size)
        ppm_tab = PPM + rng.normal(0, 0.0006)      # referencing / lock drift
        frames[f"{T:.0f} K"] = pd.DataFrame({"ppm": ppm_tab, "intensity": y})

    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in frames.items():
            df.to_excel(xw, sheet_name=name, index=False, header=False)

    ks = [m[1] for m in meta]
    dnu = abs(SHIFT_A - SHIFT_B) * SF
    kc = np.pi * dnu / np.sqrt(2)
    print(f"wrote {path}")
    print(f"  {len(frames)} tabs, {PPM.size} points each, "
          f"{PPM[0]:.2f}-{PPM[-1]:.2f} ppm, step {PPM[1]-PPM[0]:.4f} ppm")
    print(f"  N-CH3 singlets  {SHIFT_A} / {SHIFT_B} ppm  "
          f"(Dnu = {dnu:.1f} Hz at {SF} MHz), 6H, equal populations")
    print(f"  formyl CH       {FORMYL} ppm, 1H, does NOT exchange "
          f"-> use as the reference peak")
    print(f"  residual DMSO   {DMSO} ppm;  water ~{WATER} ppm (broad)")
    print(f"  signal-to-noise ~{snr} on the tallest peak")
    print()
    print("  TRUE VALUES")
    print(f"    dH! = {DH_ACT} kJ/mol,  dS! = {DS_ACT} J/mol/K")
    g = delta_g(298.15, DH_ACT, DS_ACT)
    print(f"    dG!(298.15 K) = {g:.2f} kJ/mol ({g/4.184:.2f} kcal/mol)")
    print(f"    coalescence near {np.interp(kc, ks, TEMPS):.0f} K "
          f"(k_c = {kc:.0f} s^-1)")
    print(f"    k spans {ks[0]:.2f} to {ks[-1]:.0f} s^-1 over "
          f"{TEMPS[0]:.0f}-{TEMPS[-1]:.0f} K")
    return path


if __name__ == "__main__":
    build()
