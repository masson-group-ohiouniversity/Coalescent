"""Density-matrix (Liouville-space) exchange lineshape engine.

Why this exists
---------------
The classical Kubo-Sack engine in :mod:`coalescent.lineshape` propagates one complex
magnetisation per *site* and treats scalar coupling by summing sub-spectra over
the states of passive partners.  That is exact when

  * the multiplets are first order (Delta nu >> J), and
  * the coupling partners are *passive* -- not themselves exchanging, and their
    spin states survive the chemical event.

Both assumptions fail for **mutual exchange**, where the event permutes the
labels of nuclei inside one coupled spin system (ring inversion, degenerate
rearrangement, any AB <=> BA).  There the coupling partner *is* the exchanging
nucleus, and after the jump the two become equivalent, so J stops being
observable.  A passive-J model cannot reproduce that: it keeps the splitting at
infinite rate and the fitted barrier is badly wrong.

Physics
-------
Single-quantum coherence obeys, in Liouville space,

    S(w) = d^H [ i (w I - L) + R - K ]^-1 c0

    L   commutator superoperator of the full spin Hamiltonian
        (L)_{(a,b),(a',b')} = H_{a a'} d_{b b'} - d_{a a'} H_{b' b}
    R   transverse relaxation, 1/T2 on every coherence
    K   exchange superoperator, sum over processes of
        k_p ( P_p (x) P_p^*  transferring c -> c' )  minus the outflow
    c0  rho(0) ~ sum_c p_c I-^(c)          (after a hard pulse)
    d   detection, Tr(I+ rho)

with row-major vectorisation, vec(A rho B) = (A (x) B^T) vec(rho).

A *configuration* is one chemical species or conformer, with its own shifts and
J matrix.  A process moves coherence from one configuration to another while
optionally permuting the spin labels.  That single construction covers

    N uncoupled sites          n_spin = 1, N configurations, no permutation
                               -> reduces to Kubo-Sack exactly
    mutual exchange            1 configuration, a permutation
    conformers with coupling   several configurations, with or without a
                               permutation, strong coupling throughout

Second-order (strongly coupled) multiplets need no special treatment here: the
full Hamiltonian is diagonalised, so roofing and non-binomial intensities come
out automatically.

Cost
----
The (-1)-quantum block has dimension C(2n, n-1) per configuration -- 4, 15, 56,
210, 792 for n = 2..6 spins.  It factorises further by the total magnetic
quantum number of the ket, which is exploited here: the largest sub-block for
n = 6 is 300 rather than 792, and the eigendecomposition cost falls by about an
order of magnitude.  Beyond ~7 spins this dense approach is the wrong tool.

Each sub-block is diagonalised once per parameter set and the lineshape is then
a vectorised sum of complex Lorentzians over all frequencies.  Near an
exceptional point the Liouvillian can be defective; the eigenvector condition
number is checked and a Hessenberg-based shifted solve is used instead when it
is large.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla

TWO_PI = 2.0 * np.pi

# Pauli-type single-spin operators, |0> = alpha (up), |1> = beta (down).
_SX = np.array([[0, .5], [.5, 0]], dtype=complex)
_SY = np.array([[0, -.5j], [.5j, 0]], dtype=complex)
_SZ = np.array([[.5, 0], [0, -.5]], dtype=complex)
_SM = np.array([[0, 0], [1, 0]], dtype=complex)          # I-
_ID = np.eye(2, dtype=complex)

# cond(V) above this and we stop trusting the eigenvector route
_COND_LIMIT = 1.0e8


# --------------------------------------------------------------------------
# specification
# --------------------------------------------------------------------------
@dataclass
class SpinSystem:
    """One chemical configuration: shifts in Hz and a symmetric J matrix."""

    shifts_hz: np.ndarray
    j_hz: np.ndarray | None = None
    label: str = ""

    def __post_init__(self):
        self.shifts_hz = np.asarray(self.shifts_hz, dtype=float)
        n = self.shifts_hz.size
        if self.j_hz is None:
            self.j_hz = np.zeros((n, n))
        self.j_hz = np.asarray(self.j_hz, dtype=float)
        if self.j_hz.shape != (n, n):
            raise ValueError(f"J matrix must be {n}x{n}")
        # only the upper triangle is meaningful; symmetrise defensively
        self.j_hz = np.triu(self.j_hz, 1)
        self.j_hz = self.j_hz + self.j_hz.T

    @property
    def n_spin(self) -> int:
        return int(self.shifts_hz.size)


@dataclass
class Process:
    """One elementary exchange step, ``src`` -> ``dst``, at relative rate.

    ``perm`` is the permutation of *spin labels* effected by the step: the
    nucleus sitting at position q before the event sits at position perm[q]
    after it.  ``None`` means the labels are untouched, which is the normal
    case for exchange between distinct conformers.

    ``rate`` is relative; the absolute scale is set by ``k_ref`` in
    :func:`spectrum`, and the reverse step is generated by detailed balance.
    """

    src: int
    dst: int
    perm: tuple[int, ...] | None = None
    rate: float = 1.0


# --------------------------------------------------------------------------
# spin algebra
# --------------------------------------------------------------------------
def _spin_op(n: int, i: int, s: np.ndarray) -> np.ndarray:
    """Single-spin operator ``s`` acting on spin ``i`` of an n-spin system."""
    out = np.array([[1.0 + 0j]])
    for q in range(n):
        out = np.kron(out, s if q == i else _ID)
    return out


def hamiltonian(system: SpinSystem) -> np.ndarray:
    """Full strong-coupling spin Hamiltonian in rad/s.

    No weak-coupling (first-order) approximation is made: the complete
    I_i . I_j product is kept, so second-order multiplets are exact.
    """
    n = system.n_spin
    H = np.zeros((2 ** n, 2 ** n), dtype=complex)
    Iz = [_spin_op(n, i, _SZ) for i in range(n)]
    for i in range(n):
        H += TWO_PI * system.shifts_hz[i] * Iz[i]
    if np.any(system.j_hz):
        Ix = [_spin_op(n, i, _SX) for i in range(n)]
        Iy = [_spin_op(n, i, _SY) for i in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if system.j_hz[i, j]:
                    H += TWO_PI * system.j_hz[i, j] * (
                        Ix[i] @ Ix[j] + Iy[i] @ Iy[j] + Iz[i] @ Iz[j])
    return H


def _permute_index(n: int, perm: tuple[int, ...], b: int) -> int:
    """Image of Hilbert basis index ``b`` under the label permutation."""
    new = 0
    for q in range(n):
        if (b >> (n - 1 - q)) & 1:                 # spin q is beta
            new |= 1 << (n - 1 - perm[q])
    return new


def _n_beta(n: int, b: int) -> int:
    return bin(b).count("1")


# --------------------------------------------------------------------------
# exchange matrix over configurations
# --------------------------------------------------------------------------
def _config_rates(processes, pops, k_ref, ref_process):
    """Absolute forward rates, with reverse steps from detailed balance.

    Returns a list of (src, dst, perm, rate).  For every listed process the
    reverse step is added at the rate demanded by detailed balance,
    k_fwd p_src = k_rev p_dst, so the equilibrium populations are preserved
    whatever the user asks for.  Steps inside a single configuration (mutual
    exchange) need no reverse: they are their own inverse up to the
    permutation.  A cyclic permutation and its inverse are *different*
    processes, so if both directions occur the caller must list both; nothing
    is invented here.
    """
    if not processes:
        return []
    scale = k_ref / max(processes[ref_process].rate, 1e-300)
    out = []
    for p in processes:
        k = p.rate * scale
        out.append((p.src, p.dst, p.perm, k))
        if p.src != p.dst:
            k_rev = k * pops[p.src] / max(pops[p.dst], 1e-300)
            inv = None if p.perm is None else \
                tuple(int(np.argsort(p.perm)[q]) for q in range(len(p.perm)))
            out.append((p.dst, p.src, inv, k_rev))
    return out


# --------------------------------------------------------------------------
# block construction
# --------------------------------------------------------------------------
def _blocks(systems, pops, rates, r2):
    """Build the (-1)-quantum superoperator, factorised by ket magnetisation.

    Yields (A0, c0, d) per magnetisation sector.  A0 is the full
    ``-i L + R - K`` so that A(w) = A0 + i w I.
    """
    n = systems[0].n_spin
    if any(s.n_spin != n for s in systems):
        raise ValueError("all configurations must have the same spins")
    dim = 2 ** n
    nc = len(systems)
    H = [hamiltonian(s) for s in systems]
    r2 = np.broadcast_to(np.asarray(r2, dtype=float), (nc,))

    by_beta = [[b for b in range(dim) if _n_beta(n, b) == k]
               for k in range(n + 1)]

    for k in range(n):                      # ket has k betas, bra has k+1
        kets, bras = by_beta[k], by_beta[k + 1]
        pairs = [(a, b) for b in kets for a in bras]
        m = len(pairs)
        if m == 0:
            continue
        index = {(c, a, b): c * m + i
                 for c in range(nc) for i, (a, b) in enumerate(pairs)}
        size = nc * m
        A0 = np.zeros((size, size), dtype=complex)

        # -i L  +  R      (block diagonal in the configuration)
        for c in range(nc):
            Hc = H[c]
            off = c * m
            for i, (a, b) in enumerate(pairs):
                for j, (ap, bp) in enumerate(pairs):
                    v = 0j
                    if b == bp:
                        v += Hc[a, ap]
                    if a == ap:
                        v -= Hc[bp, b]
                    if v != 0:
                        A0[off + i, off + j] += 1j * v
                A0[off + i, off + i] += r2[c]

        # -K : outflow on the diagonal, inflow through the permuted index
        for src, dst, perm, kk in rates:
            for i, (a, b) in enumerate(pairs):
                A0[index[(src, a, b)], index[(src, a, b)]] += kk
                if perm is None:
                    a2, b2 = a, b
                else:
                    a2 = _permute_index(n, perm, a)
                    b2 = _permute_index(n, perm, b)
                A0[index[(dst, a2, b2)], index[(src, a, b)]] -= kk

        # I- has matrix element 1 between |bra> and |ket> when they differ in
        # exactly one spin, that spin being alpha in the ket.
        amp = np.zeros(m)
        for i, (a, b) in enumerate(pairs):
            amp[i] = 1.0 if bin(a ^ b).count("1") == 1 else 0.0
        c0 = np.concatenate([pops[c] * amp for c in range(nc)]).astype(complex)
        d = np.concatenate([amp for _ in range(nc)]).astype(complex)
        yield A0, c0, d


# --------------------------------------------------------------------------
# lineshape
# --------------------------------------------------------------------------
def complex_spectrum(freq_hz: np.ndarray,
                     systems: list[SpinSystem],
                     populations,
                     processes: list[Process],
                     k_ref: float,
                     r2,
                     ref_process: int = 0,
                     normalise: bool = True) -> np.ndarray:
    """Complex exchange-broadened lineshape sampled at ``freq_hz``.

    The real part is absorption, the imaginary part dispersion.

    ``k_ref`` is the absolute rate of ``processes[ref_process]``; every other
    process is scaled by its ``rate`` relative to it, and reverse steps follow
    from detailed balance with ``populations``.

    With ``normalise`` the result is scaled to the same convention as
    :func:`coalescent.lineshape.spectrum`, so the two engines are interchangeable:
    the integral with respect to frequency in Hz is 1/2 (the integral over
    angular frequency is pi).  The normalisation is analytic -- the integral of
    a sum of complex Lorentzians a_j / (lam_j + i w) is pi sum(a_j) = pi d^H c0
    -- so it does not depend on the window containing the tails.
    """
    pops = np.asarray(populations, dtype=float)
    pops = pops / pops.sum()
    rates = _config_rates(processes, pops, float(k_ref), ref_process)

    w = TWO_PI * np.asarray(freq_hz, dtype=float)
    total = np.zeros(w.size, dtype=complex)
    norm = 0.0

    for A0, c0, d in _blocks(systems, pops, rates, r2):
        norm += float(np.real(d.conj() @ c0))
        lam, V = np.linalg.eig(A0)
        if np.linalg.cond(V) < _COND_LIMIT:
            a = (d.conj() @ V) * (np.linalg.solve(V, c0))
            total += (a[None, :] / (lam[None, :] + 1j * w[:, None])).sum(axis=1)
        else:
            # defective or nearly so: fall back to a shifted Hessenberg solve,
            # O(m^2) per frequency after one O(m^3) reduction.
            Hs, Q = sla.hessenberg(A0, calc_q=True)
            b = Q.conj().T @ c0
            dd = Q.conj().T @ d
            eye = np.eye(A0.shape[0])
            for q, wq in enumerate(w):
                total[q] += dd.conj() @ sla.solve(Hs + 1j * wq * eye, b)

    if normalise and norm > 0:
        total = total / norm
    return total


def spectrum(freq_hz, systems, populations, processes, k_ref, r2,
             phase: float = 0.0, ref_process: int = 0,
             normalise: bool = True) -> np.ndarray:
    """Absorption lineshape; ``phase`` mixes in the dispersion mode."""
    G = complex_spectrum(freq_hz, systems, populations, processes, k_ref, r2,
                         ref_process, normalise)
    return np.real(np.exp(1j * phase) * G)


# --------------------------------------------------------------------------
# convenience constructors
# --------------------------------------------------------------------------
def mutual_pair(nu_a_hz: float, nu_b_hz: float, j_hz: float = 0.0):
    """AB <=> BA: two mutually coupled nuclei exchanged by the process.

    Returns ``(systems, populations, processes)`` ready for :func:`spectrum`.
    """
    sys = SpinSystem([nu_a_hz, nu_b_hz], [[0.0, j_hz], [0.0, 0.0]], "AB")
    return [sys], [1.0], [Process(0, 0, perm=(1, 0))]


def two_configurations(shifts_a, shifts_b, j_a=None, j_b=None,
                       pop_a: float = 0.5, perm=None):
    """Non-mutual exchange between two conformers of the same spin system."""
    a = SpinSystem(shifts_a, j_a, "A")
    b = SpinSystem(shifts_b, j_b if j_b is not None else j_a, "B")
    return [a, b], [pop_a, 1.0 - pop_a], [Process(0, 1, perm=perm)]
