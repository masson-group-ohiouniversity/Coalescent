"""Reference Liouville-space exchange lineshape engine (full Kronecker build).

Kept as an independent implementation for tests/validate_liouville.py to
check the block-factorised production engine (coalescent/liouville.py) against.
It is not used by the application.

Density-matrix treatment: exact for strongly-coupled (second-order) spin
systems and for MUTUAL exchange, where a chemical event permutes the labels
of nuclei inside one coupled spin system.  The classical Kubo-Sack engine
cannot do either.

    S(w) = d^T [ i(w I - L) + R - K ]^-1 c0

L   frequency (commutator) superoperator of the full spin Hamiltonian
K   exchange superoperator, sum_p k_p (P_p (x) P_p* - I)
R   relaxation, R2 on every coherence
"""
from __future__ import annotations
import itertools
import numpy as np

TWO_PI = 2.0 * np.pi
SX = np.array([[0, .5], [.5, 0]], complex)
SY = np.array([[0, -.5j], [.5j, 0]], complex)
SZ = np.array([[.5, 0], [0, -.5]], complex)
SM = np.array([[0, 0], [1, 0]], complex)          # I-
ID = np.eye(2, dtype=complex)


def _op(n, i, s):
    """Single-spin operator s on spin i of an n-spin system."""
    out = np.array([[1.0 + 0j]])
    for q in range(n):
        out = np.kron(out, s if q == i else ID)
    return out


def hamiltonian(shifts_hz, J_hz):
    """Full (strong-coupling) spin Hamiltonian, rad/s."""
    n = len(shifts_hz)
    Iz = [_op(n, i, SZ) for i in range(n)]
    Ix = [_op(n, i, SX) for i in range(n)]
    Iy = [_op(n, i, SY) for i in range(n)]
    H = np.zeros((2 ** n, 2 ** n), complex)
    for i in range(n):
        H += TWO_PI * shifts_hz[i] * Iz[i]
    for i in range(n):
        for j in range(i + 1, n):
            if J_hz[i][j]:
                H += TWO_PI * J_hz[i][j] * (Ix[i] @ Ix[j] + Iy[i] @ Iy[j]
                                            + Iz[i] @ Iz[j])
    return H


def permutation_operator(n, perm):
    """Hilbert-space operator for the label permutation ``perm``.

    perm[i] = index the spin at position i is sent to.
    """
    dim = 2 ** n
    P = np.zeros((dim, dim), complex)
    for b in range(dim):
        bits = [(b >> (n - 1 - q)) & 1 for q in range(n)]   # bits[q] = spin q
        new = [0] * n
        for q in range(n):
            new[perm[q]] = bits[q]
        a = 0
        for q in range(n):
            a |= new[q] << (n - 1 - q)
        P[a, b] = 1.0
    return P


def _sq_basis(n):
    """Indices of the (-1)-quantum coherence block, row-major vec order."""
    dim = 2 ** n
    M = np.array([sum(1 if not ((b >> q) & 1) else -1
                      for q in range(n)) * 0.5 for b in range(dim)])
    keep = [a * dim + b for a in range(dim) for b in range(dim)
            if abs(M[a] - M[b] + 1.0) < 1e-9]
    return np.array(keep, dtype=int)


def build(shifts_hz, J_hz, perms_rates, r2):
    """Return (A0, c0, d) with A(w) = A0 + i w I, restricted to the SQ block."""
    n = len(shifts_hz)
    dim = 2 ** n
    H = hamiltonian(shifts_hz, J_hz)
    I = np.eye(dim, dtype=complex)
    # row-major vec: vec(A rho B) = (A (x) B^T) vec(rho)
    L = np.kron(H, I) - np.kron(I, H.T)
    K = np.zeros_like(L)
    for perm, k in perms_rates:
        P = permutation_operator(n, perm)
        K += k * (np.kron(P, P.conj()) - np.eye(dim * dim))

    Im = sum(_op(n, i, SM) for i in range(n))
    c0 = Im.reshape(-1)                       # rho(0) ~ I-
    d = Im.reshape(-1)                        # Tr(I+ rho) = vec(I-) . vec(rho)

    sq = _sq_basis(n)
    A0 = (1j * L[np.ix_(sq, sq)] + r2 * np.eye(sq.size) - K[np.ix_(sq, sq)])
    return A0, c0[sq], d[sq]


def spectrum(freq_hz, shifts_hz, J_hz, perms_rates, r2, normalise=True):
    """Absorption lineshape at ``freq_hz`` (Hz, same frame as the shifts)."""
    A0, c0, d = build(shifts_hz, J_hz, perms_rates, r2)
    w = TWO_PI * np.asarray(freq_hz, float)
    m = A0.shape[0]
    # Hessenberg reduction once, then one cheap shifted solve per frequency.
    import scipy.linalg as sla
    Hs, Q = sla.hessenberg(A0, calc_q=True)
    b = Q.conj().T @ c0
    dd = Q.conj().T @ d
    out = np.empty(w.size, complex)
    Im_ = np.eye(m)
    for q, wq in enumerate(w):
        out[q] = dd.conj() @ sla.solve(Hs + 1j * wq * Im_, b)
    y = np.real(out)
    if normalise:
        y = y / np.trapz(y, freq_hz)

    return y


def spectrum_eig(freq_hz, shifts_hz, J_hz, perms_rates, r2, normalise=True):
    """Same lineshape via one eigendecomposition; vectorised over frequency.

    A0 = V diag(lam) V^-1  ->  d^H (A0 + i w)^-1 c0 = sum_j a_j / (lam_j + i w)
    Returns (y, cond) so the caller can fall back near a defective matrix.
    """
    A0, c0, d = build(shifts_hz, J_hz, perms_rates, r2)
    lam, V = np.linalg.eig(A0)
    U = np.linalg.inv(V)
    a = (d.conj() @ V) * (U @ c0)
    w = TWO_PI * np.asarray(freq_hz, float)
    y = np.real((a[None, :] / (lam[None, :] + 1j * w[:, None])).sum(axis=1))
    if normalise:
        y = y / np.trapz(y, freq_hz)
    return y, np.linalg.cond(V)
