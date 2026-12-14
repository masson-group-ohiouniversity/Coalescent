#!/usr/bin/env python3
"""Validation of the Liouville-space engine (coalescent/liouville.py).

Every check is either an exact reduction to code that is already trusted, or a
closed-form result, or a physical limit that must hold whatever the numerics.
"""
from __future__ import annotations
import time
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from scipy.signal import find_peaks

from coalescent.lineshape import Site, spectrum as classical
import coalescent.liouville as LV

OK = FAIL = 0
def check(name, cond, detail=""):
    global OK, FAIL
    if cond: OK += 1;  print(f"  ok    {name}" + (f"   {detail}" if detail else ""))
    else:    FAIL += 1; print(f"  FAIL  {name}   {detail}")

def relerr(a, b):
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))

f = np.linspace(-200.0, 200.0, 4001)

# ---------------------------------------------------------------- 1
print("\n1. exact reduction to the Kubo-Sack engine (uncoupled sites)")
# uniform_exchange_matrix uses X_ij = kappa p_i with kappa = k_ref / p_1.
# Listing only the i<j steps at relative rate p_dst reproduces it exactly once
# detailed balance supplies the reverse steps.
for pops, ks in [((0.5, 0.5), (0.1, 5.0, 44.4, 100.0, 1e4)),
                 ((0.7, 0.3), (0.5, 20.0, 300.0)),
                 ((0.55, 0.30, 0.15), (1.0, 50.0, 500.0))]:
    nu = np.linspace(-30.0, 30.0, len(pops))
    n = len(pops)
    for k in ks:
        sites = [Site(f"S{i}", nu[i], pops[i], 2.0) for i in range(n)]
        yc = classical(f, sites, k)
        systems = [LV.SpinSystem([nu[i]]) for i in range(n)]
        procs = [LV.Process(i, j, rate=pops[j])
                 for i in range(n) for j in range(i + 1, n)]
        yl = LV.spectrum(f, systems, pops, procs, k, 2.0)
        check(f"{n} sites p={pops} k={k:g}", relerr(yl, yc) < 1e-10,
              f"rel {relerr(yl, yc):.1e}")

# ---------------------------------------------------------------- 2
print("\n2. mutual exchange of two UNCOUPLED spins == classical two-site")
for k in (0.1, 20.0, 88.9, 1000.0):
    yc = classical(f, [Site("A", -20.0, .5, 2.0), Site("B", 20.0, .5, 2.0)], k)
    sysx, pops, procs = LV.mutual_pair(-20.0, 20.0, 0.0)
    yl = LV.spectrum(f, sysx, pops, procs, k, 2.0)
    check(f"AB mutual, J=0, k={k:g}", relerr(yl, yc) < 1e-10,
          f"rel {relerr(yl, yc):.1e}")

# ---------------------------------------------------------------- 3
print("\n3. closed-form AB quartet at zero exchange")
dnu, J, r2 = 40.0, 12.0, 0.5
sysx, pops, procs = LV.mutual_pair(-dnu/2, dnu/2, J)
y0 = LV.spectrum(f, sysx, pops, procs, 0.0, r2)
C = np.hypot(dnu, J)
want_pos = np.sort([-(C+J)/2, -(C-J)/2, (C-J)/2, (C+J)/2])
idx, _ = find_peaks(y0, prominence=0.02*y0.max())
got_pos = np.sort(f[idx])
check("AB line positions", np.allclose(got_pos, want_pos, atol=0.15),
      f"want {np.round(want_pos,2)} got {np.round(got_pos,2)}")
h = y0[idx][np.argsort(f[idx])]
want_ratio = (1 + J/C) / (1 - J/C)
got_ratio = h[1] / h[0]
check("AB roofing ratio", abs(got_ratio - want_ratio) < 2e-3,
      f"want {want_ratio:.4f} got {got_ratio:.4f}")

# ---------------------------------------------------------------- 4
print("\n4. J is unobservable at fast mutual exchange")
fine = np.linspace(-5.0, 5.0, 20001)
yf = LV.spectrum(fine, sysx, pops, procs, 5.0e5, r2)
idx, _ = find_peaks(yf, prominence=0.02*yf.max())
above = fine[yf > yf.max()/2]
fwhm = above.max() - above.min()
check("collapses to one line", len(idx) == 1 and abs(fine[idx][0]) < 0.2,
      f"{len(idx)} peak(s) at {np.round(fine[idx],3)}")
check("residual width -> natural", abs(fwhm - r2/np.pi) < 0.05,
      f"fwhm {fwhm:.3f} Hz, natural {r2/np.pi:.3f} Hz")

# ---------------------------------------------------------------- 5
print("\n5. analytic normalisation")
wide = np.linspace(-4000.0, 4000.0, 400001)
for k in (0.0, 50.0, 5000.0):
    y = LV.spectrum(wide, sysx, pops, procs, k, r2)
    area = np.trapz(y, wide)
    check(f"integral 1/2, k={k:g}", abs(area - 0.5) < 1e-3, f"area {area:.6f}")

# ---------------------------------------------------------------- 6
print("\n6. block factorisation agrees with a full Kronecker build")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import liouville_reference as proto   # independent full-Kronecker build
for (nu, J, k) in [((-20., 20.), 12.0, 30.0), ((-15., 25.), 0.0, 200.0)]:
    yp = proto.spectrum(f, list(nu), [[0., J], [0., 0.]], [((1, 0), k)], 0.8)
    sx, pp, pr = LV.mutual_pair(nu[0], nu[1], J)
    yl = LV.spectrum(f, sx, pp, pr, k, 0.8)
    yl = yl / np.trapz(yl, f)
    check(f"vs prototype nu={nu} J={J}", relerr(yl, yp) < 1e-9,
          f"rel {relerr(yl, yp):.1e}")

# 3-spin mutual (cyclic), no independent reference but the two builds differ
sh = [-40.0, 0.0, 40.0]
Jm = [[0., 6., 3.], [0., 0., 6.], [0., 0., 0.]]
for k in (5.0, 500.0):
    yp = proto.spectrum(f, sh, Jm, [((1, 2, 0), k)], 1.0)
    s3 = LV.SpinSystem(sh, Jm)
    yl = LV.spectrum(f, [s3], [1.0], [LV.Process(0, 0, perm=(1, 2, 0))], k, 1.0)
    yl = yl / np.trapz(yl, f)
    check(f"3-spin cyclic, k={k:g}", relerr(yl, yp) < 1e-8,
          f"rel {relerr(yl, yp):.1e}")

# ---------------------------------------------------------------- 7
print("\n7. first-order limit reproduces the passive-J expansion")
JX, nuX = 7.0, 4000.0
yc = classical(f, [Site("A", -20., .5, 1.0, [JX]),
                   Site("B", 20., .5, 1.0, [JX])], 40.0)
sysx2, pops2, procs2 = LV.two_configurations(
    [-20.0, nuX], [20.0, nuX],
    j_a=[[0.0, JX], [0.0, 0.0]], pop_a=0.5)
yl = LV.spectrum(f, sysx2, pops2, procs2, 40.0, 1.0)
yl = yl / np.trapz(yl, f) * np.trapz(yc, f)
check("passive coupling, Dnu >> J", relerr(yl, yc) < 5e-3,
      f"rel {relerr(yl, yc):.1e}")

# ---------------------------------------------------------------- 8
print("\n8. detailed balance: populations preserved at any rate")
sysu, popu, procu = LV.two_configurations([-30.0], [30.0], pop_a=0.75)
slow = LV.spectrum(wide, sysu, popu, procu, 1e-4, 1.0)
lo = np.trapz(slow[wide < 0], wide[wide < 0]) / np.trapz(slow, wide)
check("75/25 split survives", abs(lo - 0.75) < 5e-3, f"low-field fraction {lo:.4f}")

# ---------------------------------------------------------------- 9
print("\n9. timing")
for n in (2, 3, 4, 5, 6):
    sh = list(np.linspace(-60, 60, n))
    Jf = [[7.0 if j > i else 0.0 for j in range(n)] for i in range(n)]
    perm = tuple((i + 1) % n for i in range(n))
    s = LV.SpinSystem(sh, Jf)
    t0 = time.time()
    LV.spectrum(np.linspace(-200, 200, 2048), [s], [1.0],
                [LV.Process(0, 0, perm=perm)], 30.0, 1.0)
    dt = time.time() - t0
    print(f"  {n} spins   {dt*1000:8.1f} ms   -> 8-T fit ~{dt*8*200/60:6.2f} min")

print(f"\n{OK} passed, {FAIL} failed")
sys.exit(1 if FAIL else 0)
