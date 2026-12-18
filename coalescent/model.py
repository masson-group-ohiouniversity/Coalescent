"""Parameterised multi-temperature model for one spectral region.

Nonlinear parameters (few, all physically meaningful):

  shared over temperatures
      dH_act (kJ/mol), dS_act (J/mol/K)      [Eyring mode]
      per site: delta0 (ppm), ddelta/dT (ppm/K)   -- free or fixed
      population model parameters (dH_rel, dS_rel) if 'thermo'
  per temperature
      log10 k                                 [independent mode]
      log10 R2  (intrinsic 1/T2, shared by the sites of a region)

Amplitude, zero-order phase and the polynomial baseline enter *linearly* and
are eliminated at every step by variable projection: the design matrix holds
the absorption and dispersion components plus baseline polynomials, and
lstsq returns the exact optimum for them.  Phase is recovered afterwards as
atan2(c_disp, c_abs).  This removes 4-6 parameters per temperature from the
nonlinear search and is the main reason the fit is well behaved.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import liouville as _lv
from .lineshape import (Site, TWO_PI, _expand_couplings, passive_manifold,
                        process_exchange_matrix,
                        template_exchange_matrix, uniform_exchange_matrix)

R_GAS = 8.314462618            # J / mol / K
K_B = 1.380649e-23
H_PLANCK = 6.62607015e-34


def eyring_k(T, dH_kJ, dS_J, kappa=1.0):
    """k(T) from activation parameters. dH in kJ/mol, dS in J/mol/K."""
    T = np.asarray(T, dtype=float)
    return (kappa * K_B * T / H_PLANCK) * np.exp(
        (dS_J - 1000.0 * dH_kJ / T) / R_GAS)


def delta_g(T, dH_kJ, dS_J):
    """dG! at temperature T, kJ/mol."""
    return dH_kJ - T * dS_J / 1000.0


# --------------------------------------------------------------------------
@dataclass
class SiteSpec:
    label: str
    shift_ppm: float
    multiplicity: str = ""          # 'd', 't', 'dt', ... "" = plain couplings
    dshift_dT: float = 0.0          # ppm / K
    population: float = 1.0
    couplings: list = field(default_factory=list)   # passive J in Hz
    r2_scale: float = 1.0           # relative intrinsic linewidth
    fit_shift: bool = True
    fit_dshift_dT: bool = False


@dataclass
class RegionSpec:
    name: str
    ppm_window: tuple[float, float]
    sites: list[SiteSpec]
    spectrometer_mhz: float
    population_model: str = "equal"      # equal | fixed | thermo | free
    exchange_template: np.ndarray | None = None
    ref_pair: tuple[int, int] = (0, 1)
    # Several kinetic events acting on the same sites, each with its own rate
    # constant and its own Eyring line -- an amide rotation and a ring flip,
    # say.  Each entry lists the site pairs that event swaps, by index:
    #     [[(0, 1), (2, 3)], [(0, 2), (1, 3)]]
    # Four lines coalesce to two when the faster process passes its k_c and
    # to one when the slower does.  None means the single process the
    # template / uniform matrix describes, which is unchanged.
    processes: object = None
    baseline_order: int = 1
    # One window per spectrum, {T: (lo, hi)}, when the user asked for the
    # windows to follow the signals (centre +- n x separation on each tab);
    # ``ppm_window`` is then their union.  None: the same window everywhere.
    ppm_windows: dict | None = None
    # per_temperature | global | reference | reference_scaled
    r2_mode: str = "per_temperature"
    r2_fixed: object = None              # per-temperature R2 from a reference
    t_ref: float | None = None           # reference T for the shift model
    # absorb per-tab referencing / lock drift with a rigid shift of the whole
    # region.  In VT work the lock moves with temperature, and a drift of a
    # fraction of a linewidth ruins the fit of the sharpest (slow-exchange)
    # tabs while looking perfect by eye.  Exchange never translates a whole
    # multiplet bodily, so this cannot absorb real kinetics.
    fit_shift_offset: bool = True
    # Real lines are not Lorentzian.  Field inhomogeneity and any apodisation
    # add a Gaussian component, and on a well-resolved spectrum that shows up
    # as a residual several times the noise however good the kinetics are --
    # the exchange model then trades k against the shape mismatch.  One fitted
    # Gaussian width (Hz, FWHM) for the region turns the profile into a Voigt.
    fit_gaussian: bool = True
    gauss_bounds: tuple = (0.02, 15.0)
    # One Gaussian for the series assumes the shimming is the same on every
    # tab.  On real data it is not: the Gaussian part ran 0.02-0.73 Hz from
    # tab to tab, and a tab with none, forced to carry the shared width, has
    # only exchange left to explain its Lorentzian wings -- k came out 6.4
    # s^-1 between neighbours at 0.7 and 1.7.  Per-tab widths remove that.
    gauss_per_tab: bool = False
    # allowed drift of log10 1/T2 per kelvin before the penalty bites;
    # 0 disables it and restores a fully free per-tab 1/T2
    r2_smoothness: float = 0.004
    k_bounds: tuple[float, float] = (1e-3, 1e9)
    r2_bounds: tuple[float, float] = (0.05, 500.0)
    # ------------------------------------------------------------------
    # "classical"  Kubo-Sack: one magnetisation per site, scalar coupling
    #              handled by the passive-J sub-spectrum expansion.  Exact
    #              when the multiplets are first order AND the coupling
    #              partners are not themselves exchanging.
    # "mutual"     Liouville space: the sites are the mutually coupled
    #              nuclei of ONE spin system, and the chemical event permutes
    #              their labels (ring inversion, AB <=> BA, degenerate
    #              rearrangement).  The full Hamiltonian is diagonalised, so
    #              strong coupling is exact too.  Populations are equal by
    #              symmetry, and J between the exchanging nuclei stops being
    #              observable once exchange is fast -- which is precisely
    #              what a passive-J model cannot reproduce.
    exchange_mode: str = "classical"
    # J (Hz) among the exchanging nuclei; only used when mode == "mutual".
    j_matrix: object = None
    # refine that J in the fit (the entered value seeds it).  The apparent
    # splitting read off a spectrum is smaller than J as soon as exchange
    # broadens the lines, so a measured seed is typically a few tenths of a
    # hertz low; the resolved tabs pin the true value.
    fit_j: bool = True
    # label permutation effected by the event; default is the cyclic one,
    # which for two sites is the transposition A <-> B.
    permutation: object = None
    # "conformers" Liouville space, two (or more) configurations: every
    #              conformer carries the same nuclei, coupled among
    #              themselves, at its own shifts and with its own J; the
    #              event moves the molecule from one conformer to the other
    #              without permuting the nuclei.  Populations belong to the
    #              conformers, so K, dH0 and dS0 describe conformer 0 -> 1
    #              and the sites of one conformer share its population.
    #              Exact for strong coupling; in the first-order limit the
    #              classical engine with the partner as a passive J is the
    #              same thing, so this mode matters when Delta nu is only a
    #              few J in one of the conformers.
    # configurations: one list of site indices per conformer, nucleus by
    # nucleus (index q of every list is the same nucleus).
    configurations: object = None
    # J (Hz) inside each conformer: one n_spin x n_spin matrix per conformer.
    j_conformers: object = None
    conformer_labels: object = None


# --------------------------------------------------------------------------
class RegionModel:
    """Ties a RegionSpec to the windowed data at every temperature."""

    def __init__(self, spec: RegionSpec, temps, ppm_list, y_list, sigma=None,
                 mode: str = "independent", t_index=None,
                 pop_mode: str | None = None):
        self.spec = spec
        self.T = np.asarray(temps, dtype=float)
        self.ppm = [np.asarray(p, float) for p in ppm_list]
        self.y = [np.asarray(v, float) for v in y_list]
        self.nT = len(self.T)
        self.nS = len(spec.sites)
        self.mode = mode
        self.sigma = (np.ones(self.nT) if sigma is None
                      else np.asarray(sigma, float))
        self._merged_cache = None

        lo, hi = sorted(spec.ppm_window)
        self.centre_ppm = 0.5 * (lo + hi)
        self.half_ppm = 0.5 * (hi - lo)
        # Hz offsets from window centre; sign is irrelevant but consistent
        self.f_hz = [(p - self.centre_ppm) * spec.spectrometer_mhz
                     for p in self.ppm]
        self.u = [(p - self.centre_ppm) / self.half_ppm for p in self.ppm]
        self._couplings = [_expand_couplings(s.couplings) for s in spec.sites]
        n_pass = max((len(c) for c in self._couplings), default=0)
        self._couplings = [c + [0.0] * (n_pass - len(c))
                           for c in self._couplings]
        self._Tidx = list(range(self.nT)) if t_index is None else list(t_index)
        procs = spec.processes
        self.processes = ([[tuple(int(v) for v in pr) for pr in proc]
                           for proc in procs] if procs else None)
        self.n_proc = len(self.processes) if self.processes else 1
        # stage 1 fits the populations tab by tab so that a van 't Hoff plot
        # can be drawn; stage 2 ties them together with dH0 / dS0
        self.pop_mode = pop_mode or spec.population_model
        # Who carries a population.  Normally every site; in conformers mode
        # every conformer, and its sites share it.
        self.conf = None
        if spec.exchange_mode == "conformers":
            conf = [[int(q) for q in grp] for grp in (spec.configurations or [])]
            if len(conf) < 2 or any(len(g) != len(conf[0]) for g in conf):
                raise ValueError("conformers mode needs two or more conformers "
                                 "with the same nuclei each")
            if sorted(q for g in conf for q in g) != list(range(self.nS)):
                raise ValueError("every site must belong to exactly one "
                                 "conformer")
            self.conf = conf
        self.nP = len(self.conf) if self.conf else self.nS
        self.species_labels = (list(spec.conformer_labels)
                               if self.conf and spec.conformer_labels
                               else ([f"conformer {c + 1}" for c in range(self.nP)]
                                     if self.conf else [s_.label for s_ in spec.sites]))
        # after the couplings: the reference-tab inference runs the merged
        # test, whose result is cached, and it needs the multiplet patterns
        if spec.t_ref is None:
            spec.t_ref = self._infer_t_ref()
        self._build_parameter_table()

    # ---------------- parameter bookkeeping ----------------
    # ---------------- parameter names: one process keeps the old names ----
    def _kname(self, p, i):
        return f"log10k[{i}]" if self.n_proc == 1 else f"log10k[{p}][{i}]"

    def _hname(self, p):
        return "dH_act" if self.n_proc == 1 else f"dH_act[{p}]"

    def _sname(self, p):
        return "dS_act" if self.n_proc == 1 else f"dS_act[{p}]"

    def _build_parameter_table(self):
        names, vals, lo, hi = [], [], [], []

        def add(name, v, a, b):
            names.append(name); vals.append(v); lo.append(a); hi.append(b)

        sp = self.spec
        for p in range(self.n_proc):
            if self.mode == "eyring":
                add(self._hname(p), 50.0, -50.0, 400.0)      # kJ/mol
                add(self._sname(p), 0.0, -400.0, 400.0)      # J/mol/K
            else:
                for i, T in enumerate(self.T):
                    add(self._kname(p, i), 2.0,
                        np.log10(sp.k_bounds[0]), np.log10(sp.k_bounds[1]))

        for j, s in enumerate(sp.sites):
            if s.fit_shift:
                add(f"delta0[{j}]", s.shift_ppm,
                    s.shift_ppm - 0.6 * self.half_ppm,
                    s.shift_ppm + 0.6 * self.half_ppm)
            if s.fit_dshift_dT:
                add(f"ddeltadT[{j}]", self._seed_drift(j), -0.02, 0.02)

        if sp.exchange_mode == "mutual" and sp.fit_j and sp.j_matrix is not None:
            J = np.asarray(sp.j_matrix, dtype=float)
            for a in range(self.nS):
                for b in range(a + 1, self.nS):
                    if J[a, b] != 0.0:
                        w = max(0.4 * abs(float(J[a, b])), 1.0)
                        add(f"J_mutual[{a}][{b}]", float(J[a, b]),
                            float(J[a, b]) - w, float(J[a, b]) + w)

        if sp.fit_gaussian and sp.gauss_per_tab:
            for i in range(self.nT):
                add(f"gauss_fwhm[{i}]", 0.5 * (sp.gauss_bounds[0] + 1.0),
                    sp.gauss_bounds[0], sp.gauss_bounds[1])
        elif sp.fit_gaussian:
            add("gauss_fwhm", 0.5 * (sp.gauss_bounds[0] + 1.0),
                sp.gauss_bounds[0], sp.gauss_bounds[1])

        if sp.fit_shift_offset:
            # One offset per tab.  They are made orthogonal to a constant and
            # to a linear trend in T when applied (see _offsets), because
            # those two directions are already described by delta0 and
            # ddeltadT.  Anchoring a single tab instead removes only the
            # constant degeneracy: the offsets could still imitate the linear
            # drift, wander, and hit their bounds, which put the sites in the
            # wrong place on individual tabs.
            # Bounded to about 2 Hz.  This absorbs referencing and lock
            # drift, which is a fraction of a linewidth; anything larger is
            # not drift.  Given more rope it will happily swallow a whole
            # site separation, drag the sites off their peaks on one tab, and
            # let k run away to compensate -- a local minimum the rate rescan
            # cannot escape because the shifts, not k, are what is wrong.
            lim = min(0.005, 0.25 * self.half_ppm)
            # ...but only where the region can tell an offset from the
            # populations.  Once exchange has merged the lines the tab shows
            # ONE line, and its position is p_A dA + p_B dB shifted bodily by
            # the offset -- two explanations for one number.  The fit then
            # splits them arbitrarily: on the test file it parked the offset
            # near its bound at every coalesced tab, displacing both sites by
            # the same 0.004 ppm and biasing ln K by +0.04 to +0.06 while
            # inflating its error from the 0.004 the line position actually
            # supports to 0.27.  A referencing offset belongs to the whole
            # spectrum, not to one region, and a coalesced tab carries no
            # information about it, so it is pinned there.
            merged = self._merged_tabs()
            for i in range(self.nT):
                if merged[i]:
                    add(f"shift_off[{i}]", 0.0, -1e-9, 1e-9)
                else:
                    add(f"shift_off[{i}]", 0.0, -lim, lim)

        if self.pop_mode == "thermo":
            for j in range(1, self.nP):
                add(f"dH_rel[{j}]", 0.0, -60.0, 60.0)
                add(f"dS_rel[{j}]", 0.0, -200.0, 200.0)
        elif self.pop_mode == "free":
            # ln(p_j / p_0) at each temperature -- this *is* ln K, so the
            # van 't Hoff regression reads its variance straight off
            for j in range(1, self.nP):
                for i in range(self.nT):
                    add(f"lnK[{j}][{i}]", 0.0, -12.0, 12.0)

        if sp.exchange_mode == "conformers" and sp.fit_j and sp.j_conformers:
            for c, Jc in enumerate(sp.j_conformers):
                Jc = np.asarray(Jc, dtype=float)
                n = Jc.shape[0]
                for a in range(n):
                    for b in range(a + 1, n):
                        if Jc[a, b] != 0.0:
                            w = max(0.4 * abs(float(Jc[a, b])), 1.0)
                            add(f"J_conf[{c}][{a}][{b}]", float(Jc[a, b]),
                                float(Jc[a, b]) - w, float(Jc[a, b]) + w)

        if sp.r2_mode == "reference":
            pass                                    # fully pinned
        elif sp.r2_mode == "reference_scaled":
            add("log10R2_scale", 0.0, np.log10(0.25), np.log10(4.0))
        elif sp.r2_mode == "global":
            add("log10R2", np.log10(2.0),
                np.log10(sp.r2_bounds[0]), np.log10(sp.r2_bounds[1]))
        else:
            for i in range(self.nT):
                add(f"log10R2[{i}]", np.log10(2.0),
                    np.log10(sp.r2_bounds[0]), np.log10(sp.r2_bounds[1]))

        self.pnames = names
        self.p0 = np.array(vals, float)
        self.lb = np.array(lo, float)
        self.ub = np.array(hi, float)
        self.index = {n: i for i, n in enumerate(names)}

    def get(self, theta, name, default=None):
        i = self.index.get(name)
        return default if i is None else theta[i]

    # ---------------- physical quantities ----------------
    def rates_all(self, theta):
        """Rate of every process at every temperature, shape (n_proc, nT)."""
        out = np.empty((self.n_proc, self.nT))
        for p in range(self.n_proc):
            if self.mode == "eyring":
                out[p] = eyring_k(self.T, theta[self.index[self._hname(p)]],
                                  theta[self.index[self._sname(p)]])
            else:
                out[p] = [10.0 ** theta[self.index[self._kname(p, i)]]
                          for i in range(self.nT)]
        return out

    def rates(self, theta):
        """Rate per temperature.  With one process this is the (nT,) array
        every existing caller expects; with several it is the first
        process -- use ``rates_all`` for the rest."""
        return self.rates_all(theta)[0]

    def _data_peaks(self, i, n=2, min_sep_hz=0.0):
        """ppm positions of the n tallest local maxima of tab i that are at
        least ``min_sep_hz`` apart, sorted by position (fewer if the tab has
        fewer)."""
        x = np.asarray(self.ppm[i], float)
        y = np.asarray(self.y[i], float)
        if y.size < 5:
            return []
        ys = np.convolve(y, np.ones(3) / 3.0, mode="same")  # 1-point spikes
        idx = np.flatnonzero((ys[1:-1] > ys[:-2]) & (ys[1:-1] >= ys[2:])) + 1
        idx = idx[np.argsort(-ys[idx])]
        sf = float(self.spec.spectrometer_mhz)
        out = []
        for j in idx:
            if all(abs(x[j] - x[q]) * sf >= min_sep_hz for q in out):
                out.append(j)
            if len(out) >= n:
                break
        return sorted(float(x[j]) for j in out)

    def _site_centre(self, i, guess, win):
        """Where a site's signal is on tab i, looked for within +-win ppm of
        ``guess``: the centroid of the points above half the local maximum.
        For a singlet that is the peak; for a symmetric multiplet it is the
        multiplet centre, which the tallest point is not -- with a doublet
        the tallest J-line changes from tab to tab with the noise, and
        following it read a drift ten times too large with the wrong sign."""
        x = np.asarray(self.ppm[i], float)
        y = np.asarray(self.y[i], float)
        m = np.abs(x - guess) <= win
        if m.sum() < 5:
            return None
        xs, ys = x[m], y[m]
        base = float(np.min(ys))
        ys = ys - base
        top = float(ys.max())
        if top <= 0:
            return None
        sel = ys >= 0.5 * top
        return float(np.sum(xs[sel] * ys[sel]) / np.sum(ys[sel]))

    def _infer_t_ref(self):
        """Which spectrum the site shifts were read from.

        A shift is entered as a number, but it is the position of a line on
        ONE tab, and it matters which: on real data the lines drift 12 Hz
        across the series.  Taking the number as the position at the mean
        temperature (the old default) put both lines of a 5 Hz doublet
        several Hz off on the cold tabs, where no rate could fit them, and
        every one of those tabs ended in a nonsense minimum.  The tab is
        recoverable from the data: it is the resolved one whose maxima lie
        closest to the entered shifts.
        """
        sh = np.array(sorted(s.shift_ppm for s in self.spec.sites))
        if sh.size == 0:
            return float(np.mean(self.T))
        try:
            merged = (self._merged_tabs() if sh.size > 1
                      else np.zeros(self.nT, dtype=bool))
        except Exception:
            merged = np.zeros(self.nT, dtype=bool)
        half = (0.5 * float(np.min(np.diff(sh))) if sh.size > 1
                else self.half_ppm)
        win = max(half * 0.8, 1e-4)
        best, best_d = None, np.inf
        for i in range(self.nT):
            if merged[i]:
                continue
            cs = [self._site_centre(i, v, win) for v in sh]
            if any(c is None for c in cs):
                continue
            d = float(np.mean(np.abs(np.array(cs) - sh)))
            if d < best_d:
                best_d, best = d, i
        return (float(self.T[best]) if best is not None
                else float(np.mean(self.T)))

    def _seed_drift(self, j):
        """Starting value for dshift/dT, measured from the resolved tabs.

        Started at zero this is a shallow direction and the optimiser stops
        wherever it happens to arrive: on the test file the same data gave
        drifts of +1.1e-4 and -7e-6 where the truth is +6e-5 and -6e-5, and
        ln K at the coalesced tabs -- which rides entirely on the extrapolated
        shifts -- came out anywhere between 0.335 and 0.402 for a true 0.405.

        The drift is measurable directly: follow the site's peak from the
        tab the shift was read from (t_ref) outwards, tab by tab, each time
        looking near where the previous tab put it plus the running slope,
        and regress the positions against temperature.  Searching every tab
        around the entered shift instead lost the peak as soon as the drift
        exceeded half a site separation -- two tabs in, on real data -- and
        seeded the wrong sign.  Only the resolved tabs count, because once
        exchange starts pulling the maxima together their positions are no
        longer the site shifts.
        """
        s = self.spec.sites[j]
        try:
            keep = ~self._merged_tabs()
        except Exception:
            return s.dshift_dT
        if int(keep.sum()) < 3:
            return s.dshift_dT
        pos = self._track_site(j, keep)
        if len(pos) < 3:
            return s.dshift_dT
        xs = np.array([self.T[i] for i in pos])
        ys = np.array([pos[i] for i in pos])
        slope = float(np.polyfit(xs, ys, 1)[0])
        return float(np.clip(slope, -0.02, 0.02))

    def _track_site(self, j, keep):
        """Where site j's signal is on each tab with ``keep`` set: {tab: ppm}.
        Followed outward from the tab the shift was read from, each tab
        looked for near where the previous one put it plus the running
        slope (see _seed_drift for why)."""
        s = self.spec.sites[j]
        idx = [i for i in range(self.nT) if keep[i]]
        if not idx:
            return {}
        half = 0.5 * min(abs(a.shift_ppm - b.shift_ppm)
                         for a in self.spec.sites for b in self.spec.sites
                         if a is not b) if self.nS > 1 else self.half_ppm
        win = max(half * 0.8, 1e-4)

        def track(i, centre):
            return self._site_centre(i, centre, win)

        i0 = min(idx, key=lambda i: abs(self.T[i] - self.spec.t_ref))
        p0 = track(i0, s.shift_ppm)
        if p0 is None:
            return {}
        pos = {i0: p0}
        for side in (sorted((i for i in idx if self.T[i] > self.T[i0]),
                            key=lambda i: self.T[i]),
                     sorted((i for i in idx if self.T[i] < self.T[i0]),
                            key=lambda i: -self.T[i])):
            prev_i, prev_p, slope = i0, p0, 0.0
            for i in side:
                dT = self.T[i] - self.T[prev_i]
                p = track(i, prev_p + slope * dT)
                if p is None:
                    break
                if dT != 0:
                    slope = (p - prev_p) / dT
                pos[i] = p
                prev_i, prev_p = i, p
        return pos

    def auto_windows(self, margin):
        """A window for every tab, centred on the exchanging signals of that
        tab and reaching ``margin`` ppm beyond each of them (as they stand
        under slow exchange), so that the windows follow the signals instead
        of being drawn by hand once for the series.

        The separation is measured once, on the coldest resolved spectrum,
        where the pair is best defined, and the same width is used on every
        tab.  The apparent distance between the maxima elsewhere is not it:
        exchange pulls the maxima together on the way to coalescence, so a
        window scaled tab by tab would be narrowest exactly where the lines
        are broadest, and past coalescence there is nothing to measure at
        all.  Only the centre is read from each tab: the midpoint of the
        tracked site positions while the signals are resolved, and the
        centroid of the envelope (above half its maximum) near the nearest
        resolved tab's centre once they have merged.  Returns one dict per
        tab: T, lo, hi, centre, sep (the apparent separation, for
        information), dd (the separation the width is built on), T_dd (the
        tab it was measured on) and whether the tab was resolved.
        """
        sf = float(self.spec.spectrometer_mhz)
        sh = [s.shift_ppm for s in self.spec.sites]
        dd0 = float(max(sh) - min(sh)) if len(sh) > 1 else 0.0
        if dd0 <= 0:
            raise ValueError("the sites have the same shift, so there is no "
                             "separation to scale the windows by")
        try:
            merged = self._merged_tabs()
        except Exception:
            merged = np.zeros(self.nT, dtype=bool)
        keep = ~merged
        tracks = [self._track_site(j, keep) for j in range(self.nS)]
        cen, sep = {}, {}
        for i in range(self.nT):
            ps = [t[i] for t in tracks if i in t]
            # both signals followed, and still genuinely apart
            if len(ps) == self.nS and (max(ps) - min(ps)) >= 0.4 * dd0:
                cen[i] = float(np.mean(ps))
                sep[i] = float(max(ps) - min(ps))
        if sep:
            i_dd = min(sep, key=lambda q: self.T[q])
            dd, T_dd = sep[i_dd], float(self.T[i_dd])
        else:                       # nothing tracked: the entered shifts
            dd, T_dd = dd0, None
        # The merged tabs: follow the envelope outward from the resolved
        # tabs, each tab looked for near where the previous one put it plus
        # the running drift.  Looking near the nearest resolved tab instead
        # lost a singlet that drifted more than a separation away from it,
        # and centred the window on its tail.
        env = {}
        win = max(2.0 * dd, 20.0 / sf)
        if cen:
            Tc = np.array([self.T[i] for i in cen])
            Cc = np.array([cen[i] for i in cen])
            slope0 = (float(np.polyfit(Tc, Cc, 1)[0]) if len(cen) >= 2 else 0.0)

            def follow(order, i_from):
                prev_i, prev_c, slope = i_from, cen[i_from], slope0
                for i in order:
                    dT = self.T[i] - self.T[prev_i]
                    guess = prev_c + slope * dT
                    c = self._site_centre(i, guess, win)
                    if c is None:
                        c = guess
                    elif dT != 0:
                        slope = (c - prev_c) / dT
                    env[i] = c
                    prev_i, prev_c = i, c

            i_hot = max(cen, key=lambda q: self.T[q])
            i_cold = min(cen, key=lambda q: self.T[q])
            follow(sorted((i for i in range(self.nT)
                           if i not in cen and self.T[i] > self.T[i_hot]),
                          key=lambda i: self.T[i]), i_hot)
            follow(sorted((i for i in range(self.nT)
                           if i not in cen and self.T[i] < self.T[i_cold]),
                          key=lambda i: -self.T[i]), i_cold)
            for i in range(self.nT):           # merged tabs between resolved ones
                if i in cen or i in env:
                    continue
                guess = float(np.interp(self.T[i], Tc[np.argsort(Tc)],
                                        Cc[np.argsort(Tc)]))
                c = self._site_centre(i, guess, win)
                env[i] = guess if c is None else c
        out = []
        for i in range(self.nT):
            if i in cen:
                c, resolved = cen[i], True
            else:
                guess = float(np.mean(sh))
                c = env.get(i)
                if c is None:
                    c = self._site_centre(i, guess, win)
                    if c is None:
                        c = guess
                resolved = False
            half = 0.5 * dd + float(margin)
            out.append({"T": float(self.T[i]), "lo": float(c - half),
                        "hi": float(c + half), "centre": float(c),
                                "sep": float(sep.get(i, 0.0)), "dd": dd, "T_dd": T_dd,
                        "resolved": bool(resolved)})
        return out

    def _merged_tabs(self):
        """Tabs where the exchanging signals are no longer resolved.

        Decided by asking the question directly: can ONE line describe this
        spectrum?  Fit a single Voigt plus a linear baseline and compare its
        residual with that of a two-line fit.  If one line does as well, the
        tab carries no information that separates a rigid shift from a change
        in populations, and its K must come from the ground-state law.

        Counting maxima does not work, and three attempts proved it: ripples
        on a broad hump register as peaks; the two TALLEST can both sit on
        the same line; the outermost pair can be noise at the window edges.
        A fit comparison has no such failure modes.
        """
        if getattr(self, "_merged_cache", None) is not None:
            return self._merged_cache.copy()
        from scipy.optimize import least_squares
        from scipy.special import voigt_profile
        sf = float(self.spec.spectrometer_mhz)
        sh = [s.shift_ppm for s in self.spec.sites]
        # Which sites merge into one line: all of them, or in conformers
        # mode the same nucleus across the conformers.  The "few" fit has
        # one line per group, the "many" fit one per site.
        groups = ([[g[q] for g in self.conf] for q in range(len(self.conf[0]))]
                  if self.conf else [list(range(self.nS))])
        m_few = len(groups)
        sep = (max(sh) - min(sh)) * sf if len(sh) > 1 else 0.0
        if self.conf:
            sep = max(((max(sh[q] for q in g) - min(sh[q] for q in g)) * sf
                       for g in groups), default=0.0)
        # Each trial "line" is the site's own multiplet: with bare lines a
        # fast-limit J-doublet showed two maxima and passed as resolved, so
        # the drift tracker then followed the averaged signal and read a
        # drift ten times too large.
        try:
            offs, wts = passive_manifold(self._couplings)
        except Exception:
            offs, wts = np.zeros((1, max(self.nS, 1))), np.ones(1)
        out = np.zeros(self.nT, dtype=bool)
        for i in range(self.nT):
            x = np.asarray(self.ppm[i], float)
            y = np.asarray(self.y[i], float)
            if y.size < 12 or sep <= 0:
                out[i] = True
                continue
            f = (x - 0.5 * (x[0] + x[-1])) * sf
            scale = max(float(y.max()) - float(np.median(y)), 1e-30)
            yn = (y - float(np.median(y))) / scale

            def line(c, w, j=None):
                if j is None:                       # bare line, no J
                    return voigt_profile(f - c, 1e-3, w)
                jj = min(j, offs.shape[1] - 1)
                return sum(wt * voigt_profile(f - c - offs[m, jj], 1e-3, w)
                           for m, wt in enumerate(wts))

            def design(centres, w, sites_of, bare=False):
                cols = [line(c, w, None if bare else sites_of[j])
                        for j, c in enumerate(centres)]
                cols += [np.ones_like(f), f]
                return np.column_stack(cols)

            def resid(q, n_lines, sites_of):
                D = design(q[:n_lines], 10.0 ** q[n_lines], sites_of)
                c, *_ = np.linalg.lstsq(D, yn, rcond=None)
                return yn - D @ c

            span = float(f.max() - f.min())
            centre = 0.5 * (x[0] + x[-1])
            top = float(f[np.argmax(yn)])
            w1 = np.log10(max(sep / 6.0, 0.5))
            w2 = np.log10(max(sep / 12.0, 0.4))
            # Starting points come from the data, not from the window.  The
            # lines sit wherever exchange and temperature drift put them --
            # 7 Hz from the window centre on real data -- and a two-line fit
            # started at centre +- sep/2 parked one line in the void, lost
            # to the one-line fit, and declared a fully resolved doublet
            # "merged".  Try each plausible start and keep the best; these
            # fits are tiny.
            if self.conf:
                # one line per nucleus against one per site
                few_sites = [g[0] for g in groups]
                few_c0 = [(float(np.mean([sh[q] for q in g])) - centre) * sf
                          for g in groups]
                many_sites = [q for g in groups for q in g]
                many_c0 = [(sh[q] - centre) * sf for q in many_sites]
                starts1 = [few_c0 + [w1]]
                starts2 = [many_c0 + [w2]]
            else:
                # one line against two, whatever the number of sites: the
                # question is only whether anything is resolved
                few_sites = [0]
                many_sites = [0, 1] if self.nS > 1 else [0, 0]
                starts1 = [[top, w1], [0.0, w1]]
                pk = [(p_ - centre) * sf
                      for p_ in self._data_peaks(i, 2, min_sep_hz=0.3 * sep)]
                starts2 = [[top - sep / 2.0, top + sep / 2.0, w2],
                           [-sep / 2.0, sep / 2.0, w2]]
                if len(pk) == 2:
                    starts2.insert(0, [pk[0], pk[1], w2])

            def best(starts, n_lines, sites_of, nfev):
                lo = [-span] * n_lines + [-1.5]
                hi = [span] * n_lines + [2.5]
                res = None
                for q0 in starts:
                    r = least_squares(lambda q: resid(q, n_lines, sites_of),
                                      np.clip(q0, lo, hi), bounds=(lo, hi),
                                      max_nfev=nfev)
                    if res is None or r.cost < res.cost:
                        res = r
                return res

            r1 = best(starts1, m_few, few_sites, 200)
            r2 = best(starts2, len(many_sites), many_sites, 300)
            c1 = float(np.sqrt(np.mean(r1.fun ** 2)))
            c2 = float(np.sqrt(np.mean(r2.fun ** 2)))
            # One line per group does essentially as well -> nothing to
            # deconvolute.  The ratio alone is not enough: an exchange-
            # broadened line near coalescence is flatter-topped than a
            # Lorentzian, so two Lorentzians beat one by a factor of two on
            # it right up to the fastest tab (2.7, 2.0, 2.0 on real data at
            # and past coalescence) although nothing is resolved.  So also
            # ask the many-line fit itself: if the profile it settled on has
            # a single maximum (one group), or the lines of every group sit
            # closer than their own width (several), the lines are not told
            # apart by position and the tab is merged.
            single = True
            if r2 is not None:
                q = r2.x
                nl = len(many_sites)
                wfit = 10.0 ** q[nl]
                D = design(q[:nl], wfit, many_sites)
                c, *_ = np.linalg.lstsq(D, yn, rcond=None)
                if m_few == 1:
                    # the question is whether the two CENTRES are told apart,
                    # so look at the envelope of bare lines at the fitted
                    # positions and widths, not at the J-split pattern
                    prof = design(q[:nl], wfit, many_sites, bare=True)[:, :nl] @ c[:nl]
                    if np.any(c[:nl] > 0):
                        nmax = int(np.sum((prof[1:-1] > prof[:-2])
                                          & (prof[1:-1] >= prof[2:])))
                        # a second line that is negligible next to the first
                        # is an impurity or a ripple the fit found somewhere
                        # in the window, not a second site (on real data:
                        # 0.5% of the main line, 40 Hz away, at every T)
                        weak = float(np.min(c[:nl])) < 0.1 * float(np.max(c[:nl]))
                        single = nmax < 2 or weak
                else:
                    pos = 0
                    single = True
                    for g in groups:
                        cs = q[pos:pos + len(g)]
                        pos += len(g)
                        if float(np.max(cs) - np.min(cs)) > 2.0 * wfit:
                            single = False
            out[i] = (c1 <= 1.20 * c2) or single
        # Exchange only merges lines as the temperature rises, so once a tab
        # is merged every hotter tab is too, whatever its own test said.
        order = np.argsort(self.T)
        seen = False
        for i in order:
            if out[i]:
                seen = True
            elif seen:
                out[i] = True
        self._merged_cache = out
        return out.copy()

    def gauge_directions(self):
        """Directions in parameter space along which the model cannot change.

        ``_offsets`` subtracts the constant and linear-in-T components from
        the per-tab shifts, so adding any multiple of those two vectors to the
        shift_off block leaves every predicted spectrum bit-for-bit identical.
        They are free parameters that carry no information: pure gauge.

        Left in, they wreck the error bars.  The covariance is built from the
        (pseudo-)inverse of J^T J, and a direction the model ignores appears
        there with a singular value set only by finite-difference noise --
        1e-2 against a leading value of 1e7 on real data.  Inverting that
        injects its square into the covariance, inflating the uncertainty of
        parameters that are perfectly well determined.  Returning them here
        lets the covariance be computed on the identifiable subspace instead.

        Returns an ``(n_par, k)`` array, empty when there is no such freedom.
        """
        if not self.spec.fit_shift_offset or getattr(self, "_raw_offsets", False):
            return np.zeros((self.p0.size, 0))
        cols = [f"shift_off[{i}]" for i in range(self.nT)]
        if any(c not in self.index for c in cols):
            return np.zeros((self.p0.size, 0))
        free = ~self._merged_tabs()
        if free.sum() < 3:
            return np.zeros((self.p0.size, 0))
        rows = [self.index[c] for c in cols]
        if self.nT < 3:
            basis = [np.ones(self.nT)]
        else:
            basis = [np.ones(self.nT), self.T - self.T.mean()]
        G = np.zeros((self.p0.size, len(basis)))
        for j, b in enumerate(basis):
            G[rows, j] = np.where(free, b, 0.0)
        # orthonormalise so the projection below is well behaved
        Q, _ = np.linalg.qr(G)
        return Q[:, :len(basis)]

    def _offsets(self, theta):
        """Per-tab rigid shifts, with the parts delta0 and ddeltadT already
        cover projected out."""
        if not self.spec.fit_shift_offset:
            return np.zeros(self.nT)
        raw = np.array([theta[self.index[f"shift_off[{i}]"]]
                        for i in range(self.nT)])
        # A spectrum fitted on its own with the site shifts held (a killed
        # spectrum, see fitting._fit_killed_tab): nothing else describes its
        # rigid shift, so the offset is taken as it is.
        if getattr(self, "_raw_offsets", False):
            return raw
        if self.nT < 3:
            return raw - raw.mean()
        A = np.column_stack([np.ones(self.nT), self.T - self.T.mean()])
        coef, *_ = np.linalg.lstsq(A, raw, rcond=None)
        return raw - A @ coef

    def shifts_ppm(self, theta, iT):
        sp = self.spec
        dT = self.T[iT] - sp.t_ref
        off = float(self._offsets(theta)[iT])
        out = np.empty(self.nS)
        for j, s in enumerate(sp.sites):
            d0 = self.get(theta, f"delta0[{j}]", s.shift_ppm)
            dd = self.get(theta, f"ddeltadT[{j}]", s.dshift_dT)
            out[j] = d0 + dd * dT + off
        return out

    def populations(self, theta, iT):
        """Population of every species: the sites, or in conformers mode the
        conformers (length ``nP``)."""
        sp = self.spec
        nP = self.nP
        if self.pop_mode == "equal":
            return np.full(nP, 1.0 / nP)
        if self.pop_mode == "fixed":
            p = (np.array([sp.sites[g[0]].population for g in self.conf], float)
                 if self.conf else np.array([s.population for s in sp.sites], float))
            return p / p.sum()
        g = np.zeros(nP)
        if self.pop_mode == "free":
            for j in range(1, nP):
                g[j] = theta[self.index[f"lnK[{j}][{iT}]"]]
        else:                                            # thermo
            T = self.T[iT]
            for j in range(1, nP):
                dH = theta[self.index[f"dH_rel[{j}]"]] * 1000.0
                dS = theta[self.index[f"dS_rel[{j}]"]]
                g[j] = -(dH - T * dS) / (R_GAS * T)
        g -= g.max()
        p = np.exp(g)
        return p / p.sum()

    def r2(self, theta, iT):
        # a multiplier used only by the sensitivity analysis, so that the
        # intrinsic linewidth can be perturbed whatever mode set it
        extra = getattr(self, "_r2_extra", 1.0)
        mode = self.spec.r2_mode
        if mode in ("reference", "reference_scaled"):
            base = float(np.asarray(self.spec.r2_fixed)[self._Tidx[iT]])
            if mode == "reference_scaled":
                base *= 10.0 ** theta[self.index["log10R2_scale"]]
            return base * extra
        if mode == "global":
            return extra * 10.0 ** theta[self.index["log10R2"]]
        return extra * 10.0 ** theta[self.index[f"log10R2[{iT}]"]]

    # ---------------- lineshape -> design matrix ----------------
    def _complex_shape(self, theta, iT):
        """Complex lineshape G(nu) at temperature index iT (unit integral)."""
        sp = self.spec
        d = self.shifts_ppm(theta, iT)
        nu = (d - self.centre_ppm) * sp.spectrometer_mhz
        p = self.populations(theta, iT)
        r2b = self.r2(theta, iT)
        R = np.array([r2b * s.r2_scale for s in sp.sites])
        k = self.rates(theta)[iT]
        offsets, weights = passive_manifold(self._couplings)

        if sp.exchange_mode == "mutual":
            # Liouville space.  The passive-J expansion still applies on top:
            # partners *outside* the exchanging set keep their spin state
            # through the event, so each configuration of that manifold just
            # displaces every nucleus and the sub-spectra add as before.
            n = self.nS
            perm = tuple(sp.permutation) if sp.permutation is not None \
                else tuple((i + 1) % n for i in range(n))
            J = np.zeros((n, n)) if sp.j_matrix is None \
                else np.asarray(sp.j_matrix, dtype=float).copy()
            for a in range(n):                  # refined by the fit
                for b in range(a + 1, n):
                    v = self.get(theta, f"J_mutual[{a}][{b}]", None)
                    if v is not None:
                        J[a, b] = J[b, a] = float(v)
            procs = [_lv.Process(0, 0, perm=perm)]
            total = np.zeros(self.f_hz[iT].size, dtype=complex)
            for off, wt in zip(offsets, weights):
                sysm = [_lv.SpinSystem(nu + off, J)]
                total += wt * _lv.complex_spectrum(
                    self.f_hz[iT], sysm, [1.0], procs, k, r2b)
            return total

        if sp.exchange_mode == "conformers":
            # Two or more conformers of one coupled spin system, exchanging
            # without permuting the nuclei; each conformer's sites share its
            # population.  Passive partners outside the system add their
            # manifold as before.
            n_spin = len(self.conf[0])
            Js = []
            for c in range(self.nP):
                Jc = (np.zeros((n_spin, n_spin)) if not sp.j_conformers
                      else np.asarray(sp.j_conformers[c], dtype=float).copy())
                for a in range(n_spin):
                    for b in range(a + 1, n_spin):
                        v = self.get(theta, f"J_conf[{c}][{a}][{b}]", None)
                        if v is not None:
                            Jc[a, b] = Jc[b, a] = float(v)
                Js.append(Jc)
            # conformer 0 -> c at the rate ratio the populations demand, so
            # that k stays the rate of 0 -> 1 (the Eyring convention here)
            procs = [_lv.Process(0, c, rate=(p[c] / p[1] if c > 1 else 1.0))
                     for c in range(1, self.nP)]
            total = np.zeros(self.f_hz[iT].size, dtype=complex)
            for off, wt in zip(offsets, weights):
                sysm = [_lv.SpinSystem(nu[g] + off[g], Js[c])
                        for c, g in enumerate(self.conf)]
                total += wt * _lv.complex_spectrum(
                    self.f_hz[iT], sysm, p, procs, k, r2b)
            return total

        if self.processes:
            ks = self.rates_all(theta)[:, iT]
            X = sum(process_exchange_matrix(float(ks[q]), p, pairs)
                    for q, pairs in enumerate(self.processes))
        elif sp.exchange_template is None:
            X = uniform_exchange_matrix(k, p, sp.ref_pair)
        else:
            X = template_exchange_matrix(k, p, sp.exchange_template,
                                         sp.ref_pair)

        w = TWO_PI * self.f_hz[iT]
        base = (np.diag(R) - X).astype(complex)
        n = self.nS
        eye = np.eye(n)
        total = np.zeros(w.size, dtype=complex)
        for off, wt in zip(offsets, weights):
            w0 = TWO_PI * (nu + off)
            A = base[None] + 1j * (w[:, None] - w0[None, :])[:, :, None] * eye
            M = np.linalg.solve(A, np.broadcast_to(p, (w.size, n))[..., None])
            total += wt * M[:, :, 0].sum(axis=1)
        return total

    def _gauss_broaden(self, G, iT, theta):
        """Convolve with a Gaussian -> Voigt lines.  Linear, so it applies to
        the absorption and dispersion components alike and leaves the
        variable-projection structure untouched."""
        w = self.get(theta, f"gauss_fwhm[{iT}]", None)
        if w is None:
            w = self.get(theta, "gauss_fwhm", 0.0)
        f = self.f_hz[iT]
        if w is None or w <= 0 or f.size < 5:
            return G
        step = abs(float(np.median(np.diff(f))))
        if step <= 0:
            return G
        sigma = w / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        n = int(np.ceil(4.0 * sigma / step))
        if n < 1:
            return G
        # A kernel wider than the window is pointless (the line would be
        # flatter than the baseline it sits on), and np.convolve's "same"
        # mode returns the LONGER of its two inputs, so such a kernel would
        # hand back a vector the wrong length and crash the design matrix.
        n = min(n, G.size - 1)
        t = np.arange(-n, n + 1) * step
        k = np.exp(-0.5 * (t / sigma) ** 2)
        k /= k.sum()
        # "full" then the central G.size samples == a "same" that is always
        # aligned with the signal, whichever input is longer.
        re = np.convolve(G.real, k, mode="full")[n:n + G.size]
        im = np.convolve(G.imag, k, mode="full")[n:n + G.size]
        return re + 1j * im

    def design(self, theta, iT):
        G = self._gauss_broaden(self._complex_shape(theta, iT), iT, theta)
        cols = [G.real, G.imag]
        u = self.u[iT]
        for m in range(self.spec.baseline_order + 1):
            cols.append(u ** m)
        return np.column_stack(cols)

    def predict(self, theta, iT):
        D = self.design(theta, iT)
        c, *_ = np.linalg.lstsq(D, self.y[iT], rcond=None)
        return D @ c, c

    def residuals(self, theta):
        out = []
        for i in range(self.nT):
            fit, _ = self.predict(theta, i)
            out.append((self.y[i] - fit) / self.sigma[i])
        pen = self._r2_smoothness(theta)
        if pen.size:
            out.append(pen)
        return np.concatenate(out)

    def n_prior_rows(self):
        """How many residual entries are prior, not data."""
        return int(self._r2_smoothness(self.p0).size)

    def _r2_smoothness(self, theta):
        """Penalise 1/T2 jumping between neighbouring temperatures.

        1/T2 is a relaxation rate: it varies smoothly with temperature and
        cannot be 70 s^-1 at one tab when it is 1.7 at the one below.  Left
        entirely free it does exactly that, because where exchange broadening
        is large k and 1/T2 supply the same width -- on the test data the
        fit parked 1/T2 at its lower bound at three temperatures and threw
        14.1 at a fourth, and those tabs then had to be discarded because
        their rate was meaningless.

        A first-difference penalty on log10 1/T2 removes that freedom without
        imposing a functional form: the data may still bend the curve, but
        each step must be paid for.  SMOOTH_DECADES_PER_K sets the exchange
        rate -- 0.004 decades/K allows about 10% per 10 K step, comfortably
        more than relaxation actually moves, so the penalty only bites on the
        unphysical excursions.
        """
        if self.spec.r2_mode != "per_temperature" or self.nT < 3:
            return np.zeros(0)
        w = getattr(self.spec, "r2_smoothness", 0.004)
        if not w or w <= 0:
            return np.zeros(0)
        v = np.array([theta[self.index[f"log10R2[{i}]"]]
                      for i in range(self.nT)])
        dT = np.diff(self.T)
        scale = w * np.maximum(np.abs(dT), 1e-6)
        return np.diff(v) / scale

    # ---------------- reporting helpers ----------------
    def linear_terms(self, theta, iT):
        _, c = self.predict(theta, iT)
        amp = float(np.hypot(c[0], c[1]))
        phase = float(np.degrees(np.arctan2(c[1], c[0])))
        return amp, phase, c[2:]

    def n_free_per_temperature(self):
        return 2 + (self.spec.baseline_order + 1)
