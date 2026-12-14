#!/usr/bin/env python3
"""Self-tests for the lineshape engine.  Run:  python tests/validate.py"""

from __future__ import annotations

import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from scipy.linalg import expm

from coalescent.lineshape import (TWO_PI, Site, coalescence_rate, spectrum,
                            uniform_exchange_matrix)

FAIL = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}   {detail}")
    if not ok:
        FAIL.append(name)


def t_normalisation():
    # tolerance is set by truncation of the Lorentzian tails at the window
    # edge (~2e-4 here), not by the solver
    f = np.linspace(-4000, 4000, 400001)
    for k in (0.01, 10, 1e3, 1e5):
        y = spectrum(f, [Site("A", 25, .5, 2.5), Site("B", -25, .5, 2.5)], k)
        I = np.trapz(y, f) * TWO_PI
        check(f"integral conserved, k={k:g}", abs(I - np.pi) < 1e-3,
              f"{I:.5f} vs pi (window truncation ~2e-4)")


def t_limits():
    f = np.linspace(-400, 400, 200001)
    # slow exchange: FWHM = (1/T2 + k)/pi and the peak stays put
    for k in (0.5, 2.0, 5.0):
        y = spectrum(f, [Site("A", 25, .5, 0.5), Site("B", -25, .5, 0.5)], k)
        m = np.abs(f - 25) < 25
        yy, ff = y[m], f[m]
        i = yy.argmax()
        half = yy[i] / 2
        w = ff[i:][yy[i:] <= half][0] - ff[:i][yy[:i] <= half][-1]
        pred = (0.5 + k) / np.pi
        check(f"slow-exchange linewidth, k={k}", abs(w - pred) / pred < 0.02,
              f"{w:.4f} vs {pred:.4f} Hz")
    # fast exchange: single line at the population-weighted mean
    y = spectrum(f, [Site("A", 25, .75, 0.5), Site("B", -25, .25, 0.5)], 1e6)
    check("fast-exchange centroid", abs(f[y.argmax()] - 12.5) < 0.05,
          f"{f[y.argmax()]:.3f} vs 12.5 Hz")
    # coalescence at k = pi*dnu/sqrt(2)
    d2 = []
    for s in (0.8, 1.0, 1.25):
        y = spectrum(f, [Site("A", 25, .5, 0.5), Site("B", -25, .5, 0.5)],
                     coalescence_rate(50.) * s)
        d2.append(np.gradient(np.gradient(y, f), f)[np.argmin(np.abs(f))])
    check("coalescence at pi*dnu/sqrt(2)",
          d2[0] > 0 > d2[2] and abs(d2[1]) < 0.02 * abs(d2[0]),
          f"curvature {d2[0]:+.2e} / {d2[1]:+.2e} / {d2[2]:+.2e}")


def t_time_domain():
    """Frequency-domain matrix inverse vs time-domain propagation + FT."""
    f = np.linspace(-150, 150, 201)

    def fid(sites, k, dt=2e-5, n=2 ** 19):
        nu = np.array([s.nu_hz for s in sites])
        p = np.array([s.population for s in sites]); p = p / p.sum()
        R = np.array([s.r2 for s in sites])
        L = 1j * np.diag(TWO_PI * nu) - np.diag(R) + uniform_exchange_matrix(k, p)
        E = expm(L * dt)
        M = p.astype(complex).copy()
        g = np.empty(n, complex)
        for i in range(n):
            g[i] = M.sum(); M = E @ M
        g[0] *= 0.5
        t = np.arange(n) * dt
        return np.array([np.real(np.sum(g * np.exp(-1j * TWO_PI * v * t)) * dt)
                         for v in f])

    cases = [("2 equal sites", [Site("A", 25, .5, 2.5), Site("B", -25, .5, 2.5)]),
             ("2 sites 80:20", [Site("A", 30, .8, 3.3), Site("B", -40, .2, 1.7)]),
             ("3 sites uneven", [Site("A", 40, .5, 2.), Site("B", 0, .3, 2.),
                                 Site("C", -35, .2, 3.)])]
    for name, sites in cases:
        for k in (5., 120., 900.):
            a = spectrum(f, sites, k); b = fid(sites, k)
            d = np.max(np.abs(a - b)) / np.max(np.abs(a))
            check(f"time-domain agreement, {name}, k={k:g}", d < 1e-6,
                  f"rel dev {d:.1e}")


def t_multiplets():
    """Passive-J sub-spectrum bookkeeping vs an explicit expanded site set."""
    f = np.linspace(-200, 200, 4001)

    def explicit(nus, ps, r2s, Js, k, npass):
        cfg = list(itertools.product([.5, -.5], repeat=npass))
        st, idx = [], {}
        for si, (nu, p, r2) in enumerate(zip(nus, ps, r2s)):
            for ci, c in enumerate(cfg):
                idx[(si, ci)] = len(st)
                st.append(Site(f"{si}{ci}",
                               nu + sum(m * J for m, J in zip(c, Js[si])),
                               p / len(cfg), r2))
        n = len(st); T = np.zeros((n, n))
        for ci in range(len(cfg)):
            for a in range(len(nus)):
                for b in range(len(nus)):
                    if a != b:
                        T[idx[(b, ci)], idx[(a, ci)]] = 1.0
        return spectrum(f, st, k, exchange_template=T,
                        ref_pair=(idx[(0, 0)], idx[(1, 0)]))

    for k in (3., 60., 800.):
        a = spectrum(f, [Site("A", 20, .5, 1.5, [7.]),
                         Site("B", -20, .5, 1.5, [7.])], k)
        b = explicit([20, -20], [.5, .5], [1.5, 1.5], [[7.], [7.]], k, 1)
        d = np.max(np.abs(a - b)) / a.max()
        check(f"doublet<->doublet vs explicit, k={k:g}", d < 1e-10, f"{d:.1e}")
    for k in (5., 120.):
        a = spectrum(f, [Site("A", 35, .7, 2.0, [[7., 2]]),
                         Site("B", -25, .3, 3.0, [[4., 2]])], k)
        b = explicit([35, -25], [.7, .3], [2.0, 3.0],
                     [[7., 7.], [4., 4.]], k, 2)
        d = np.max(np.abs(a - b)) / a.max()
        check(f"triplets, different J, 70:30, k={k:g}", d < 1e-10, f"{d:.1e}")


def t_detailed_balance():
    for pops in ([.5, .5], [.8, .2], [.5, .3, .2], [.4, .35, .15, .10]):
        p = np.array(pops)
        X = uniform_exchange_matrix(37.0, p)
        flux = X * p[None, :]
        check(f"detailed balance, p={pops}",
              np.allclose(flux - flux.T, 0, atol=1e-12) and
              np.allclose(X.sum(axis=0), 0, atol=1e-12),
              f"max asym {np.max(np.abs(flux - flux.T)):.1e}")
        check(f"  k convention X[1,0]=k, p={pops}", abs(X[1, 0] - 37.0) < 1e-9,
              f"{X[1, 0]:.6f}")


def t_vant_hoff_consistency():
    """The reverse barrier must reproduce k(B->A) = k(A->B) p_A / p_B."""
    from coalescent.fitting import reverse_activation, vant_hoff_regression
    from coalescent.model import R_GAS, eyring_k

    dH, dS, dH0, dS0 = 64.0, 10.0, 5.0, 10.0
    T = np.arange(240.0, 341.0, 10.0)
    lnK = (dS0 - 1000.0 * dH0 / T) / R_GAS

    vh = vant_hoff_regression(T, lnK)
    check("van 't Hoff recovers dH0 / dS0 exactly",
          abs(vh.dH - dH0) < 1e-8 and abs(vh.dS - dS0) < 1e-6,
          f"dH0={vh.dH:.8f}, dS0={vh.dS:.6f}")

    fwd = type("E", (), dict(dH=dH, dS=dS, cov=np.zeros((2, 2))))()
    rev = reverse_activation(fwd, vh, T.min(), T.max())
    K = np.exp(lnK)                                  # K = p_B / p_A
    lhs = eyring_k(T, rev.dH, rev.dS)                # k(B->A)
    rhs = eyring_k(T, dH, dS) / K                    # k(A->B) * p_A / p_B
    d = float(np.max(np.abs(lhs - rhs) / rhs))
    check("reverse rate satisfies detailed balance", d < 1e-9, f"rel dev {d:.1e}")

    # dG!(rev) - dG!(fwd) = -dG0 at every temperature
    from coalescent.model import delta_g
    d2 = np.max(np.abs((delta_g(T, rev.dH, rev.dS) - delta_g(T, dH, dS))
                       + delta_g(T, dH0, dS0)))
    check("dG!(B->A) - dG!(A->B) = -dG0", d2 < 1e-9, f"max dev {d2:.1e} kJ/mol")


if __name__ == "__main__":
    t_normalisation(); t_limits(); t_detailed_balance()
    t_vant_hoff_consistency()
    t_multiplets(); t_time_domain()
    print()
    if FAIL:
        print(f"{len(FAIL)} FAILURES: {FAIL}"); sys.exit(1)
    print("all checks passed")
