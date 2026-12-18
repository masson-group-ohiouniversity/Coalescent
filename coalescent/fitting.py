"""Fitting strategy: per-temperature rates -> Eyring -> global refinement."""

from __future__ import annotations

from dataclasses import dataclass, field

import copy
import numpy as np
import scipy.linalg as sla
from scipy.optimize import least_squares

from .model import (H_PLANCK, K_B, R_GAS, RegionModel, RegionSpec, delta_g,
                    eyring_k)


@dataclass
class EyringResult:
    dH: float                 # kJ/mol
    dS: float                 # J/mol/K
    cov: np.ndarray           # 2x2 covariance of (dH, dS)
    dG_298: float
    dG_298_err: float
    T_best: float             # temperature of minimum dG! variance
    dG_best: float
    dG_best_err: float
    source: str = ""

    @property
    def dH_err(self):
        return float(np.sqrt(max(self.cov[0, 0], 0.0)))

    @property
    def dS_err(self):
        return float(np.sqrt(max(self.cov[1, 1], 0.0)))

    @property
    def correlation(self):
        d = np.sqrt(self.cov[0, 0] * self.cov[1, 1])
        return float(self.cov[0, 1] / d) if d > 0 else np.nan


def _dg_stats(dH, dS, cov, T):
    """dG!(T) and its standard error, keeping the dH/dS correlation."""
    g = np.array([1.0, -T / 1000.0])            # d(dG)/d(dH, dS), kJ/mol
    var = float(g @ cov @ g)
    return delta_g(T, dH, dS), float(np.sqrt(max(var, 0.0)))


def _t_min_variance(cov, T_lo, T_hi):
    """T where var(dG!) is smallest -- the best-determined temperature."""
    a, b, c = cov[0, 0], cov[0, 1], cov[1, 1]
    if c <= 0:
        return 0.5 * (T_lo + T_hi)
    T = 1000.0 * b / c
    return float(np.clip(T, T_lo, T_hi))


def eyring_regression(T, k, k_err=None, weighting=None) -> EyringResult:
    """Linear fit of ln(k/T) vs 1/T.

    ``weighting``:
      "ols"      ordinary least squares (k_err ignored);
      "weighted" 1/sigma^2 weights from the formal errors, sigma = k_err/k,
                 covariance scaled by the reduced chi^2;
      "floor"    as "weighted" but with sigma^2 = (k_err/k)^2 + s_sys^2,
                 s_sys chosen so that the reduced chi^2 of the line is 1.
                 The per-tab errors are formal and, on real data, an order
                 of magnitude below the scatter about the line, which is
                 systematic and roughly uniform in ln k; without the floor
                 the line hangs on the two or three most precise points.
                 With it, points still count less where k is genuinely
                 poorly determined, but no point dominates.  When the
                 formal errors already explain the scatter, s_sys = 0 and
                 this is the plain weighted fit.
    ``weighting=None`` with k_err given is the plain weighted fit (no
    floor), which the pooled link regression still uses; without k_err it
    is ordinary least squares.

    The per-region "linear fit" is ordinary least squares.  It is the line
    on the plot, and the R^2 next to it has to describe THAT line; a
    weighted line with an R^2 quoted about it satisfied nobody (0.75 for a
    visibly good series).  The pooled regression of a link group keeps the
    weights: there the point is to let a badly determined region count
    less, and it is only the starting point of the joint fit anyway.
    """
    T = np.asarray(T, float)
    k = np.asarray(k, float)
    y = np.log(k / T)
    x = 1.0 / T
    A = np.column_stack([np.ones_like(x), x])
    dof = max(len(y) - 2, 1)
    s_sys = 0.0
    if k_err is None or weighting == "ols":
        rel = np.ones_like(y)
    else:
        rel = np.clip(np.asarray(k_err, float) / k, 1e-6, 10.0)

    def _solve(ss):
        Wd = 1.0 / (rel ** 2 + ss ** 2)
        ATA_ = (A * Wd[:, None]).T @ A
        beta_ = np.linalg.solve(ATA_, (A * Wd[:, None]).T @ y)
        r_ = y - A @ beta_
        return beta_, ATA_, float(np.sum(Wd * r_ ** 2)), Wd

    if k_err is not None and weighting == "floor":
        # the floor: grow s_sys until the line's reduced chi^2 is 1.  Not
        # what the app calls "weighted": on real data s_sys is forty times
        # the formal errors, the weights come out uniform and the line lands
        # on the unweighted one -- correct, but it made the choice look dead.
        _, _, chi, _ = _solve(0.0)
        if chi / dof > 1.0:
            lo, hi = 0.0, 10.0
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if _solve(mid)[2] / dof > 1.0:
                    lo = mid
                else:
                    hi = mid
            s_sys = hi
    beta, ATA, chi, Wd = _solve(s_sys)
    resid = y - A @ beta
    s2 = chi / dof
    cov_beta = s2 * np.linalg.inv(ATA)

    # beta = [intercept, slope];  dH = -R*slope/1000,  dS = R*(intercept - ln(kB/h))
    dH = -R_GAS * beta[1] / 1000.0
    dS = R_GAS * (beta[0] - np.log(K_B / H_PLANCK))
    J = np.array([[0.0, -R_GAS / 1000.0],
                  [R_GAS, 0.0]])
    cov = J @ cov_beta @ J.T

    dG298, e298 = _dg_stats(dH, dS, cov, 298.15)
    Tb = _t_min_variance(cov, T.min(), T.max())
    dGb, eb = _dg_stats(dH, dS, cov, Tb)
    src = ("ordinary least-squares ln(k/T) vs 1/T"
           if (k_err is None or weighting == "ols") else
           (f"weighted ln(k/T) vs 1/T (sigma_sys = {s_sys:.3f} in ln k "
            f"added to each point's error)" if weighting == "floor"
            else "weighted ln(k/T) vs 1/T regression (1/sigma^2 from the "
                 "formal errors, covariance scaled by the reduced chi^2)"))
    res = EyringResult(dH, dS, cov, dG298, e298, Tb, dGb, eb, source=src)
    res.s_sys = float(s_sys)
    return res


# --------------------------------------------------------------------------
@dataclass
class ThermoResult:
    """Ground-state thermodynamics of site 0 -> site j, from the populations."""
    pair: str
    dH: float                 # kJ/mol
    dS: float                 # J/mol/K
    cov: np.ndarray
    dG_298: float
    dG_298_err: float
    T_best: float
    dG_best: float
    dG_best_err: float
    lnK: np.ndarray = None    # per temperature, from the tab-by-tab fit
    lnK_err: np.ndarray = None
    source: str = ""

    @property
    def dH_err(self):
        return float(np.sqrt(max(self.cov[0, 0], 0.0)))

    @property
    def dS_err(self):
        return float(np.sqrt(max(self.cov[1, 1], 0.0)))

    @property
    def correlation(self):
        d = np.sqrt(self.cov[0, 0] * self.cov[1, 1])
        return float(self.cov[0, 1] / d) if d > 0 else np.nan


def vant_hoff_regression(T, lnK, lnK_err=None, pair="0->1") -> ThermoResult:
    """Weighted linear fit of ln K vs 1/T.

        ln K = dS0/R - dH0/(R T)

    K = p_j / p_0, so dH0 and dS0 refer to the process site 0 -> site j and
    have the same direction as the activation parameters when the exchange
    reference pair is (0, 1).
    """
    T = np.asarray(T, float)
    y = np.asarray(lnK, float)
    w = (np.ones_like(y) if lnK_err is None
         else 1.0 / np.clip(np.asarray(lnK_err, float), 1e-6, 50.0))
    x = 1.0 / T
    A = np.column_stack([np.ones_like(x), x])
    W = np.diag(w ** 2)
    ATA = A.T @ W @ A
    beta = np.linalg.solve(ATA, A.T @ W @ y)
    resid = y - A @ beta
    s2 = float(resid @ W @ resid) / max(len(y) - 2, 1)
    cov_beta = s2 * np.linalg.inv(ATA)

    dH = -R_GAS * beta[1] / 1000.0
    dS = R_GAS * beta[0]
    J = np.array([[0.0, -R_GAS / 1000.0], [R_GAS, 0.0]])
    cov = J @ cov_beta @ J.T
    dG298, e298 = _dg_stats(dH, dS, cov, 298.15)
    Tb = _t_min_variance(cov, T.min(), T.max())
    dGb, eb = _dg_stats(dH, dS, cov, Tb)
    return ThermoResult(pair, dH, dS, cov, dG298, e298, Tb, dGb, eb,
                        source="weighted ln K vs 1/T regression")


def reverse_activation(eyr, vh, T_lo, T_hi, cross_cov=None):
    """Activation parameters for the reverse step, B -> A.

    Detailed balance gives k(B->A) = k(A->B) p_A / p_B exactly, so
        dH!(B->A) = dH!(A->B) - dH0,   dS!(B->A) = dS!(A->B) - dS0
    with the full covariance of the difference (the cross-covariance between
    the activation and ground-state parameters is available from the global
    fit and is included when supplied).
    """
    dH = eyr.dH - vh.dH
    dS = eyr.dS - vh.dS
    C = np.zeros((4, 4))
    C[:2, :2] = eyr.cov
    C[2:, 2:] = vh.cov
    if cross_cov is not None:
        C[:2, 2:] = cross_cov
        C[2:, :2] = cross_cov.T
    J = np.array([[1.0, 0.0, -1.0, 0.0], [0.0, 1.0, 0.0, -1.0]])
    cov = J @ C @ J.T
    dG298, e298 = _dg_stats(dH, dS, cov, 298.15)
    Tb = _t_min_variance(cov, T_lo, T_hi)
    dGb, eb = _dg_stats(dH, dS, cov, Tb)
    return EyringResult(dH, dS, cov, dG298, e298, Tb, dGb, eb,
                        source="reverse step, from detailed balance")


@dataclass
class RegionFit:
    model: RegionModel                 # global (Eyring) model, used tabs only
    theta_independent: np.ndarray
    model_independent: object          # per-tab model, covering every tab
    theta_independent_T: np.ndarray
    used_mask: np.ndarray
    k_per_T: np.ndarray
    k_err: np.ndarray
    theta_eyring: np.ndarray
    eyring_linear: EyringResult
    eyring_global: EyringResult
    rmse: np.ndarray
    diagnostics: dict = field(default_factory=dict)
    vant_hoff_linear: list = field(default_factory=list)   # one per minor site
    vant_hoff_global: list = field(default_factory=list)
    eyring_reverse: object = None
    # one entry per kinetic process; entry 0 duplicates the fields above
    procs: list = field(default_factory=list)
    # Which loaded spectra ``model_independent`` holds (indices into the
    # arrays above), or None when it holds them all.  A killed spectrum is
    # not in it: it takes no part in the fit, and its own fit, made
    # afterwards for display, is in ``killed_fits`` {index: (model, theta)}.
    tab_index: object = None
    killed_fits: dict = field(default_factory=dict)

    def tab(self, i):
        """The tab-by-tab fit of loaded spectrum ``i``: (model, theta, index
        of that spectrum in the model)."""
        i = int(i)
        if i in self.killed_fits:
            m, th = self.killed_fits[i]
            return m, th, 0
        if self.tab_index is None:
            return self.model_independent, self.theta_independent, i
        j = int(np.flatnonzero(np.asarray(self.tab_index) == i)[0])
        return self.model_independent, self.theta_independent, j


def _multistart_k(model: RegionModel, theta, n_grid=41, local_r2=False):
    """Grid scan of log10 k (and R2) at each temperature.

    ``local_r2`` restricts the R2 search to a small factor around the value
    already in ``theta`` -- used on the second pass, when R2 has been fitted
    and only k needs re-checking for a better basin.
    """
    lo, hi = np.log10(model.spec.k_bounds)
    grid = np.linspace(max(lo, -1.0), min(hi, 7.0), n_grid)
    th = theta.copy()
    for p_, i in [(p_, i) for p_ in range(model.n_proc)
                  for i in range(model.nT)]:
        kn = model._kname(p_, i)
        best, best_val = None, np.inf
        key = {"global": "log10R2", "per_temperature": f"log10R2[{i}]"}.get(
            model.spec.r2_mode)
        if key is None:
            r2_grid = [None]
        elif local_r2:
            j = model.index[key]
            r2_grid = np.clip(theta[j] + np.log10([0.5, 0.75, 1.0, 1.4, 2.0]),
                              model.lb[j], model.ub[j])
        else:
            r2_grid = np.log10([0.5, 2.0, 8.0, 30.0])
        for g in grid:
            th[model.index[kn]] = g
            for lr2 in r2_grid:
                if key:
                    th[model.index[key]] = lr2
                fit, _ = model.predict(th, i)
                v = float(np.sum((model.y[i] - fit) ** 2))
                if v < best_val:
                    best_val, best = v, (g, lr2)
        th[model.index[kn]] = best[0]
        if key:
            th[model.index[key]] = best[1]
    return np.clip(th, model.lb, model.ub)


def _covariance(res, n_data, n_par, gauge=None, n_prior=0):
    """Parameter covariance from the least_squares Jacobian.

    ``gauge`` lists directions the model is exactly invariant along (see
    :meth:`RegionModel.gauge_directions`).  They must be removed before
    inverting: the model ignores them, so their singular value is set only by
    finite-difference noise, and squaring its reciprocal injects a huge term
    into the covariance -- inflating the error on parameters that are in fact
    well determined.  The covariance is therefore computed on the identifiable
    complement and mapped back, which is the same as conditioning on a choice
    of gauge.  The degrees of freedom follow the reduced parameter count.
    """
    J = np.asarray(res.jac)
    if n_prior:
        # The smoothness prior is not data.  Left in, it tightens every error
        # bar as though the extra rows were measurements -- on the test set
        # that turned dH! = 13.74 +- 0.10 into 13.73 +- 0.03 while the value
        # barely moved, i.e. a threefold "improvement" that was entirely the
        # prior talking.  Errors are reported from the data alone.
        J = J[:-n_prior]
        n_data = max(n_data - n_prior, 1)
    C = None
    if gauge is not None and np.size(gauge):
        G = np.asarray(gauge)
        if G.ndim == 1:
            G = G[:, None]
        try:
            C = sla.null_space(G.T)          # orthonormal, (n_par, n_par - k)
        except Exception:
            C = None
    n_eff = n_par if C is None else int(C.shape[1])
    dof = max(n_data - n_eff, 1)
    cost = res.cost
    if n_prior:                          # residual sum over the data only
        r = np.asarray(res.fun)
        cost = 0.5 * float(np.sum(r[:-n_prior] ** 2))
    s2 = 2.0 * cost / dof
    try:
        Jw = J if C is None else J @ C
        _, sv_all, VT_all = np.linalg.svd(Jw, full_matrices=False)
        tol = (np.finfo(float).eps * max(Jw.shape)
               * (sv_all[0] if sv_all.size else 0.0))
        good = sv_all > tol
        sv, VT = sv_all[good], VT_all[good]
        cov = s2 * (VT.T / sv ** 2) @ VT
        if C is not None:
            cov = C @ cov @ C.T
        # A direction the data cannot see at all is truncated above, and the
        # pseudo-inverse then contributes NOTHING to the variance along it --
        # so a parameter that is completely unidentifiable comes back as
        # perfectly known.  That let a rate that has no effect on a fully
        # averaged lineshape (k1 at 380-400 K, wrong by 174x) pass the
        # identifiability gate with a tiny error bar.  Anything with weight on
        # a truncated direction is reported as infinitely uncertain, which is
        # what it is.  Gauge and pinned directions were removed through C
        # before the SVD, so they do not trip this.
        if (~good).any():
            Vn = VT_all[~good]                        # rows: null directions
            Vn_theta = Vn if C is None else Vn @ C.T   # back to parameter space
            weight = (Vn_theta ** 2).sum(axis=0)
            bad = weight > 1e-6
            cov[bad, :] = np.inf
            cov[:, bad] = np.inf
        return cov
    except np.linalg.LinAlgError:
        return np.full((n_par, n_par), np.nan)


def _covariance_given(res, n_data, n_par, fixed, gauge=None,
                      n_prior=0):
    """Covariance conditional on the parameters in ``fixed`` being known.

    Holding a parameter fixed and removing a gauge direction are the same
    operation -- both restrict the covariance to a subspace -- so this simply
    adds a unit vector per fixed parameter to the gauge set.

    It is needed because where a rate is unidentifiable (deep in fast
    exchange, k and 1/T2 supply the same single Lorentzian width) J^T J is
    near singular for a real reason, not a gauge one.  Marginalising over a
    rate that could be anything makes everything correlated with it look
    uncertain too.  The useful question for such a tab is what the data say
    about the populations *given* that we are discarding its rate.
    """
    cols = []
    if gauge is not None and np.size(gauge):
        G = np.asarray(gauge)
        cols.append(G[:, None] if G.ndim == 1 else G)
    for q in sorted(set(fixed)):
        e = np.zeros((n_par, 1))
        e[q, 0] = 1.0
        cols.append(e)
    if not cols:
        return _covariance(res, n_data, n_par, n_prior=n_prior)
    return _covariance(res, n_data, n_par, gauge=np.hstack(cols),
                       n_prior=n_prior)


def profile_k(model, theta, i, span=1.2, n=9, max_nfev=150, p=0):
    """Interval for k at one temperature, measured instead of linearised.

    The covariance answers "how fast does the misfit grow if k moves and
    nothing else does", linearised at one point.  Where k and 1/T2 trade that
    is the wrong question and the wrong geometry: it reports k uncertain by a
    factor of hundreds at temperatures where the exchange term is 90% of the
    linewidth and k is really good to a few per cent.

    So ask the question directly.  Pin k, let everything else refit, and see
    where the misfit actually degrades.  Returns (lo, hi) in s^-1 bracketing
    the values the data still tolerate, or (nan, nan) if the scan is flat --
    which is itself the honest answer that k is unmeasurable there.
    """
    q = model.index[model._kname(p, i)]
    base = float(theta[q])
    grid = base + np.linspace(-span, span, n)
    grid = grid[(grid >= model.lb[q]) & (grid <= model.ub[q])]
    if grid.size < 3:
        return float("nan"), float("nan")
    costs = []
    for g in grid:
        lb, ub = model.lb.copy(), model.ub.copy()
        lb[q], ub[q] = g - 1e-9, g + 1e-9
        th = theta.copy()
        th[q] = g
        th = np.clip(th, lb, ub)
        try:
            r = least_squares(model.residuals, th, bounds=(lb, ub),
                              x_scale="jac", max_nfev=max_nfev)
            costs.append(float(r.cost))
        except Exception:
            costs.append(float("inf"))
    costs = np.asarray(costs, dtype=float)
    if not np.isfinite(costs).any():
        return float("nan"), float("nan")
    cmin = float(np.nanmin(costs))
    # residuals are already noise-normalised, so cost = chi^2 / 2; allow for
    # a model that does not fit perfectly by scaling with the achieved misfit
    ndat = max(int(model.y[0].size) * model.nT - model.p0.size, 1)
    s2 = max(2.0 * cmin / ndat, 1e-12)
    thresh = cmin + 0.5 * s2
    ok = costs <= thresh
    if ok.all() or not ok.any():
        return float("nan"), float("nan")
    lo_i, hi_i = int(np.argmax(ok)), int(len(ok) - 1 - np.argmax(ok[::-1]))
    def edge(a, b):
        ca, cb = costs[a], costs[b]
        if not np.isfinite(ca) or not np.isfinite(cb) or ca == cb:
            return grid[b]
        f = (thresh - cb) / (ca - cb)
        return grid[b] + f * (grid[a] - grid[b])
    g_lo = grid[lo_i] if lo_i == 0 else edge(lo_i - 1, lo_i)
    g_hi = grid[hi_i] if hi_i == len(grid) - 1 else edge(hi_i + 1, hi_i)
    return float(10.0 ** g_lo), float(10.0 ** g_hi)


class _Hopeless(Exception):
    """Raised from inside a fit that can no longer end below its target."""

    def __init__(self, best):
        super().__init__("the fit can no longer reach its target")
        self.best = best


def _watched(fun, target, per_iter, max_iter, window=20):
    """``fun``, with a watch on the fit that is running on it.

    For a fit whose result is used only if its cost ends below ``target``.
    Every ``window`` iterations (``per_iter`` evaluations each: one Jacobian
    by finite differences and a step) the lowest cost so far is compared
    with the one a window earlier, and that pace is carried over the
    iterations that are left.  If even so the cost stays above ``target``,
    twice in a row, :class:`_Hopeless` is raised and the fit ends there.

    A fit that is already below ``target`` is never stopped, and one that is
    not stopped runs exactly as it would without the watch: the residuals
    are passed through untouched.
    """
    block = int(window) * int(per_iter)
    budget = int(max_iter) * int(per_iter)
    state = {"n": 0, "best": np.inf, "mark": None, "strikes": 0}

    def f(theta):
        r = fun(theta)
        c = 0.5 * float(np.dot(r, r))
        state["n"] += 1
        if c < state["best"]:
            state["best"] = c
        if state["mark"] is None:
            state["mark"] = c
        elif state["n"] % block == 0:
            best, mark = state["best"], state["mark"]
            state["mark"] = best
            if best <= target:
                state["strikes"] = 0
            else:
                left = max(budget - state["n"], 0) / block
                pace = min(best / mark, 1.0) if mark > 0 else 1.0
                if best * pace ** left > target:
                    state["strikes"] += 1
                    if state["strikes"] >= 2:
                        raise _Hopeless(best)
                else:
                    state["strikes"] = 0
        return r
    return f


def _fit_region_core(spec: RegionSpec, temps, ppm_list, y_list, sigma=None,
                     verbose=True, max_nfev=4000, max_rel_k_err=1.0,
                     min_temperatures=4, killed=None, forced=None,
                     progress=None, eyring_weighting="ols",
                     killed_vh=None) -> RegionFit:
    """Two-stage fit of the spectra it is given (see :func:`fit_region`, which
    takes the killed spectra out before calling this).

    ``forced`` lists temperatures to keep in the Eyring analysis even though
    the rate there is poorly determined -- the estimate is still the best one
    available, and whether an imprecise point is worth using is a judgement
    for the experimenter, not the program's.

    ``killed`` is used here only for a spectrum with no signal in its window
    (found below): it stays in the model with negligible weight and takes no
    part in the Eyring analysis.  Spectra the user killed never arrive here.

    ``max_rel_k_err`` drops temperatures at which the lineshape carries no
    rate information -- deep in the slow- or fast-exchange limit the spectrum
    is a pair of Lorentzians or a single Lorentzian and k is unidentifiable,
    so those tabs contribute only systematic misfit to the Eyring analysis.
    They are still fitted and reported, just not used for dH!/dS!.
    """
    n_data = sum(len(v) for v in y_list)

    # The starting shifts are only starting values -- they are refined, and
    # being 10-20 Hz out changes nothing.  What the fit genuinely cannot do is
    # separate two sites started on top of each other, so check that instead.
    d = sorted(s.shift_ppm for s in spec.sites)
    gaps_hz = [(b - a) * spec.spectrometer_mhz for a, b in zip(d, d[1:])]
    if gaps_hz and min(gaps_hz) < 2.0:
        raise ValueError(
            f"region '{spec.name}': two sites start only "
            f"{min(gaps_hz):.1f} Hz apart. They must be placed on distinct "
            "peaks -- pick them from the lowest-temperature (slow exchange) "
            "spectrum, where the signals are resolved.")

    # ---- stage 1: independent rate at every temperature -------------------
    capped = []
    # Only for exact pinning.  'reference_scaled' already has a fitted factor
    # for a reference that relaxes differently, and capping first would
    # pre-empt it and distort the shape of the 1/T2 profile it is fitting.
    if spec.r2_mode == "reference":
        spec, capped = _cap_reference_r2(spec, ppm_list, y_list)
        if verbose and capped:
            print(f"  reference 1/T2 capped at {len(capped)} temperature(s): "
                  "it exceeded the observed linewidth, which exchange cannot "
                  "do")

    pop_free = spec.population_model in ("thermo", "free")
    def _say(f, msg):
        if progress:
            progress(f, msg)

    def _tracked(model, lo, hi, msg, scale=120.0):
        """Residual function that nudges the bar as the optimiser works.

        scipy's least_squares takes no callback, so the only honest signal of
        activity is how many residual evaluations it has asked for.  The bar
        approaches ``hi`` without reaching it, so it always moves and never
        claims to have finished a stage it is still in.
        """
        state = {"n": 0}

        def f(theta):
            state["n"] += 1
            if progress and state["n"] % 5 == 0:
                frac = lo + (hi - lo) * (1.0 - np.exp(-state["n"] / scale))
                progress(frac, f"{msg} ({state['n']} evaluations)")
            return model.residuals(theta)
        return f

    # A window with nothing in it -- a spectrum referenced so far off that
    # its peaks fall outside the window -- must be set aside before anything
    # is fitted.  Left in, it has no rate to give and drags the shared
    # shifts, drift and Gaussian towards fitting noise, and the global stage
    # then crawled for tens of thousands of evaluations (real data: one
    # spectrum 0.107 ppm off the others).  Its residuals are made negligible
    # and it is treated as killed; the panel says why.
    amps = np.array([float(np.max(y) - np.median(y)) for y in y_list])
    med_amp = float(np.median(amps)) if amps.size else 0.0
    nosig = (amps < 0.05 * med_amp) if med_amp > 0 else np.zeros(amps.size, bool)
    no_signal_T = [float(t) for t, f in zip(temps, nosig) if f]
    if nosig.any():
        sigma = (np.ones(len(y_list)) if sigma is None
                 else np.asarray(sigma, float).copy())
        sigma[nosig] *= 1e6
        killed = list(killed or []) + no_signal_T

    _say(0.02, "scanning rate constants")
    m1 = RegionModel(spec, temps, ppm_list, y_list, sigma, mode="independent",
                     pop_mode="free" if pop_free else None)
    th0 = _multistart_k(m1, m1.p0)
    _say(0.15, "fitting each temperature")
    r1 = least_squares(_tracked(m1, 0.15, 0.45, "fitting each temperature"),
                       th0, bounds=(m1.lb, m1.ub),
                       x_scale="jac", max_nfev=max_nfev,
                       verbose=2 if verbose else 0)
    # Second pass.  The first grid scan ran with the *initial* chemical
    # shifts, so an individual temperature can be left in a local minimum --
    # it shows up as a single point far off the Eyring line while every other
    # point sits on it.  Now that the shared parameters are optimised, rescan
    # k at each temperature on a finer grid and refine again; keep the result
    # only if it genuinely fits better.
    _say(0.45, "re-scanning for a better minimum")
    th_b = _multistart_k(m1, r1.x, n_grid=81, local_r2=True)
    cost_b = 0.5 * float(np.sum(m1.residuals(th_b) ** 2))
    if cost_b < r1.cost * 0.999:        # the rescan found a better basin
        r1b = least_squares(
            _tracked(m1, 0.48, 0.62, "refitting from the better minimum"),
            th_b, bounds=(m1.lb, m1.ub), x_scale="jac", max_nfev=max_nfev,
            verbose=2 if verbose else 0)
        if r1b.cost < r1.cost:
            if verbose:
                print(f"  rescan escaped a local minimum "
                      f"({2 * r1.cost:.4g} -> {2 * r1b.cost:.4g})")
            r1 = r1b
    # A free shift drift can trap this stage: a wrong k at a few temperatures
    # is partly absorbed by the drift, and the rescan then finds no better
    # basin because the lines are predicted in the wrong place (two methyl
    # singlets 60 Hz apart came out with k = 16 s^-1 where 1100 was right, at
    # three temperatures in a row, while the same series without the drift
    # was fitted correctly).  So: fit once more with the drift held at the
    # sites' fixed value, release it from there, and keep whichever basin
    # fits the data better.
    drift = [n for n in m1.index if n.startswith("ddeltadT[")]
    if drift:
        _say(0.5, "second start, drift held")
        spec_nd = copy.deepcopy(spec)
        for s_ in spec_nd.sites:
            s_.fit_dshift_dT = False
        m1n = RegionModel(spec_nd, temps, ppm_list, y_list, sigma, mode="independent",
                          pop_mode="free" if pop_free else None)
        rn = least_squares(m1n.residuals, _multistart_k(m1n, m1n.p0),
                           bounds=(m1n.lb, m1n.ub), x_scale="jac", max_nfev=max_nfev)
        thc = r1.x.copy()
        for name, q in m1n.index.items():
            if name in m1.index:
                thc[m1.index[name]] = rn.x[q]
        for j_, s_ in enumerate(spec.sites):
            if f"ddeltadT[{j_}]" in m1.index:
                thc[m1.index[f"ddeltadT[{j_}]"]] = float(np.clip(
                    s_.dshift_dT, m1.lb[m1.index[f"ddeltadT[{j_}]"]],
                    m1.ub[m1.index[f"ddeltadT[{j_}]"]]))
        # This start is kept only if it ends below the first fit, so it is
        # watched and dropped once it plainly cannot.  Where the lines move
        # with temperature a model without drift cannot follow them, and the
        # start it hands over is far off: two singlets 6 Hz apart that move by
        # 15 Hz over the series began here at 700 times the chi2 of the first
        # fit and crept down by half a percent in 4000 iterations -- 220,000
        # evaluations, ten minutes for one region -- to be thrown away.  A
        # start that is already below the first fit is never interrupted.
        try:
            r1c = least_squares(
                _watched(_tracked(m1, 0.52, 0.62, "refitting with the drift released"),
                         r1.cost, thc.size + 1, max_nfev),
                thc, bounds=(m1.lb, m1.ub), x_scale="jac", max_nfev=max_nfev,
                verbose=2 if verbose else 0)
        except _Hopeless as stop:
            r1c = None
            if verbose:
                print(f"  the start without drift was dropped: chi2 {2 * stop.best:.4g} "
                      f"against {2 * r1.cost:.4g}, and no longer falling")
        if r1c is not None and r1c.cost < r1.cost:
            if verbose:
                print(f"  the start without drift found a better basin "
                      f"({2 * r1.cost:.4g} -> {2 * r1c.cost:.4g})")
            r1 = r1c

    k_all = m1.rates_all(r1.x)
    k = k_all[0]
    P = m1.n_proc

    def _k_errors(res_, k_):
        """Data-only and prior-included k errors for a converged fit.

        A parameter whose bounds have been closed on a value (ln K at a
        merged tab, the offset where the lines are not resolved) is still a
        column of the Jacobian, and that column is not zero -- the model
        depends on it.  Left in, the covariance marginalises over it as if
        it were free, and the degeneracy the pinning removed from the FIT
        comes straight back in the ERROR: k at 350 K came out right to 10%
        with a reported uncertainty of 540x.  What the optimiser cannot move,
        the covariance must condition on.

        ``k_`` is (n_proc, nT); the errors come back the same shape.
        """
        pinned = [q for q in range(res_.x.size)
                  if m1.ub[q] - m1.lb[q] < 1e-6]
        c = _covariance_given(res_, n_data, res_.x.size, pinned,
                              gauge=m1.gauge_directions(),
                              n_prior=m1.n_prior_rows())
        cp = c
        if m1.n_prior_rows():
            cp = _covariance_given(res_, n_data, res_.x.size, pinned,
                                   gauge=m1.gauge_directions())
        e = np.empty_like(k_)
        ep = np.empty_like(k_)
        for p_ in range(m1.n_proc):
            for i in range(m1.nT):
                q = m1.index[m1._kname(p_, i)]
                e[p_, i] = k_[p_, i] * np.log(10) * np.sqrt(max(c[q, q], 0.0))
                ep[p_, i] = k_[p_, i] * np.log(10) * np.sqrt(max(cp[q, q], 0.0))
        return c, e, ep

    cov1, kerr_all, kerrp_all = _k_errors(r1, k_all)
    k_err, k_err_post = kerr_all[0], kerrp_all[0]

    rmse, noise_hf, misfit = _misfit(m1, r1.x)

    # ln K = ln(p_j / p_0) is a fitted parameter itself, so its variance comes
    # straight off the diagonal -- no delta-method approximation needed
    lnK, lnK_err = {}, {}
    if pop_free:
        for j in range(1, m1.nP):
            idxs = [m1.index[f"lnK[{j}][{i}]"] for i in range(m1.nT)]
            lnK[j] = np.array([r1.x[q] for q in idxs])
            lnK_err[j] = np.array([np.sqrt(max(cov1[q, q], 0.0)) for q in idxs])

    # ---- select temperatures that actually constrain k -------------------
    # Two questions, not one.  "Is k precise from this spectrum alone" is the
    # data-only error.  "Is k precise given what we know" also uses the
    # smoothness of 1/T2 -- and that is knowledge, not an assumption of
    # convenience: relaxation is set by tumbling and field homogeneity, both
    # smooth in T, and the unconstrained fit answers instead with 0.05 s^-1
    # (a 0.016 Hz linewidth, physically impossible) or 14 s^-1 next to 1.7.
    # Deep in fast exchange the exchange term is 86-97% of the width, so k is
    # insensitive to what is left: +-20% on 1/T2 moves k by ~3%.
    #
    # A tab admitted on that basis must clear a second test.  If holding 1/T2
    # smooth makes the spectrum fit WORSE, something the model does not know
    # about is broadening it -- another process, an unresolved coupling, a
    # degrading sample -- and that would now be pushed into k.  So the
    # residual has to stay in line with the tabs that need no help.
    force_set = {round(float(t), 3) for t in (forced or [])}
    kill_set = {round(float(t), 3) for t in (killed or [])}
    killed_mask = np.array([round(float(t), 3) in kill_set for t in m1.T])
    # the user's own kills, as distinct from the automatic exclusions that
    # are folded into killed_mask below: only these are shown as killed
    user_killed_mask = killed_mask & ~np.array(
        [float(t) in no_signal_T for t in m1.T])
    # A spectrum the model grossly fails to describe (residual many times
    # the others') carries no rate: whatever k it reports is the model
    # bending around something it does not know about.  Excluded from the
    # analysis like a killed point, and reported.
    ref_mis = misfit[~killed_mask] if (~killed_mask).any() else misfit
    med_mis = float(np.nanmedian(ref_mis)) if ref_mis.size else float("nan")
    # The bar is high on purpose: a spectrum that merely fits worse than
    # its neighbours (an impurity in a wide window; 6.7x the noise against
    # 1.3x for the rest on real data) still gives a perfectly good rate and
    # must stay.  This is for spectra the model cannot describe at all.
    unfit = (np.isfinite(misfit) & (misfit > max(20.0 * med_mis, 10.0))
             & ~killed_mask
             & ~np.array([round(float(t), 3) in force_set for t in m1.T]))
    unfittable_T = [float(m1.T[i]) for i in range(m1.nT) if unfit[i]]
    killed_mask = killed_mask | unfit

    def _gate(k_, e_data, e_post, misfit_):
        """Which tabs have a usable rate, and which needed the prior."""
        rel_d = np.where(k_ > 0, e_data / np.maximum(k_, 1e-30), np.inf)
        rel_p = np.where(k_ > 0, e_post / np.maximum(k_, 1e-30), np.inf)
        good_d = np.isfinite(rel_d) & (rel_d <= max_rel_k_err)
        okm = np.ones(m1.nT, dtype=bool)
        if m1.n_prior_rows():
            good = misfit_[good_d]
            if good.size:
                okm = misfit_ <= max(2.0 * float(np.median(good)), 3.0)
        rel_ = np.where(good_d, rel_d, np.where(okm, rel_p, np.inf))
        kp = np.isfinite(rel_) & (rel_ <= max_rel_k_err)
        con = kp & ~good_d
        if kp.sum() < min_temperatures:                # keep the best ones
            order = np.argsort(np.where(np.isfinite(rel_), rel_, np.inf))
            kp = np.zeros_like(kp)
            kp[order[:max(min_temperatures, 2)]] = True
        if force_set:
            kp |= np.array([round(float(t), 3) in force_set for t in m1.T])
        kp = kp & ~killed_mask
        if kp.sum() < 2:
            raise ValueError(
                "too few temperatures left after removing the points you "
                "killed -- revive one by double-clicking it on the Eyring plot")
        return kp, con & kp

    def _gate_all(k_a, e_a, ep_a, misfit_):
        ks, cs = [], []
        for p_ in range(P):
            try:
                kp, con = _gate(k_a[p_], e_a[p_], ep_a[p_], misfit_)
            except ValueError as exc:
                raise ValueError(f"process {p_ + 1}: {exc}") from None
            ks.append(kp); cs.append(con)
        return np.array(ks), np.array(cs)

    keep_all, constrained_all = _gate_all(k_all, kerr_all, kerrp_all, misfit)
    keep, constrained = keep_all[0], constrained_all[0]

    # ---- rescue: refit from the trend before giving up on a tab ----------
    # A tab near coalescence has two minima -- the true rate, and a fully
    # averaged line with 1/T2 (and, with free populations, K) bent to
    # reproduce the width and position -- and the per-tab scan can land in
    # the wrong one: k = 1e9 s-1 at 278 K between 5.5 at 275.5 and 8.5 at
    # 283 on real data.  Its neighbours know better.  Seed such a tab from
    # the Eyring trend of the tabs that passed, and from their linewidths and
    # populations, refit that tab alone, and keep the result only if the tab
    # fits better than it did.
    def _trend_log10k(keep_):
        idx = np.flatnonzero(keep_ & np.isfinite(k) & (k > 0))
        if idx.size < 3:
            return None
        x = 1.0 / m1.T[idx]
        y = np.log(k[idx] / m1.T[idx])
        slopes = [(y[b] - y[a]) / (x[b] - x[a])
                  for a in range(x.size) for b in range(a + 1, x.size)
                  if x[b] != x[a]]
        if not slopes:
            return None
        sl = float(np.median(slopes))
        ic = float(np.median(y - sl * x))
        return lambda T_: (sl / T_ + ic + np.log(T_)) / np.log(10.0)

    def _tab_params(i):
        names = {f"log10R2[{i}]", f"shift_off[{i}]", f"gauss_fwhm[{i}]"}
        names |= {m1._kname(p_, i) for p_ in range(P)}
        out = []
        for q, nm in enumerate(m1.pnames):
            if (nm in names or (nm.startswith("lnK[")
                                and nm.endswith(f"][{i}]"))) \
                    and m1.ub[q] - m1.lb[q] > 1e-6:
                out.append(q)
        return out

    def _clipq(q, v):
        return float(np.clip(v, m1.lb[q], m1.ub[q]))

    rescued = []
    off_fac = {i: fac for i, fac in _eyring_outliers(m1.T, k, k_err, keep)}
    trend = _trend_log10k(keep & np.array([off_fac.get(i, 1.0) < 10.0
                                           for i in range(m1.nT)]))
    cand = [i for i in range(m1.nT) if not killed_mask[i]
            and (not keep[i] or off_fac.get(i, 1.0) >= 10.0)]
    if trend is not None and cand:
        x_new = r1.x.copy()
        good = np.flatnonzero(keep & np.array([off_fac.get(i, 1.0) < 10.0
                                               for i in range(m1.nT)]))
        for i in cand:
            qs = _tab_params(i)
            if not qs:
                continue
            x_try = x_new.copy()
            q = m1.index[m1._kname(0, i)]
            x_try[q] = _clipq(q, trend(m1.T[i]))
            key = f"log10R2[{i}]"
            if key in m1.index:
                vals = [x_new[m1.index[f"log10R2[{j}]"]] for j in good
                        if f"log10R2[{j}]" in m1.index]
                if vals:
                    x_try[m1.index[key]] = _clipq(m1.index[key],
                                                  float(np.median(vals)))
            key = f"shift_off[{i}]"
            if key in m1.index:
                x_try[m1.index[key]] = _clipq(m1.index[key], 0.0)
            if pop_free:
                for j in range(1, m1.nP):
                    key = f"lnK[{j}][{i}]"
                    if key not in m1.index:
                        continue
                    src = [jj for jj in good if f"lnK[{j}][{jj}]" in m1.index]
                    ys = [x_new[m1.index[f"lnK[{j}][{jj}]"]] for jj in src]
                    if len(src) >= 3:
                        a_, b_ = np.polyfit(1.0 / m1.T[src], ys, 1)
                        v = a_ / m1.T[i] + b_
                    elif src:
                        v = float(np.median(ys))
                    else:
                        continue
                    x_try[m1.index[key]] = _clipq(m1.index[key], v)

            def f_tab(sub, base=x_try, qs=qs, i=i):
                th = base.copy()
                th[qs] = sub
                fit_, _ = m1.predict(th, i)
                return (m1.y[i] - fit_) / m1.sigma[i]

            chi_old = float(np.sum(f_tab(x_new[qs], base=x_new) ** 2))
            try:
                rr = least_squares(f_tab, x_try[qs],
                                   bounds=(m1.lb[qs], m1.ub[qs]),
                                   x_scale="jac", max_nfev=200)
            except Exception:                              # noqa: BLE001
                continue
            # A tab whose rate is unidentifiable (the runaway, fully
            # averaged solution) is worth nothing as it stands, so a fit from
            # the trend that is nearly as good is preferred even if it is
            # not better; a tab that passed keeps its fit unless the trend
            # genuinely improves it.
            if 2.0 * rr.cost < (0.999 if keep[i] else 1.5) * chi_old:
                x_new[qs] = rr.x
                rescued.append(i)
        if rescued:
            _say(0.47, "refitting tabs that fell off the trend")
            r1 = least_squares(
                _tracked(m1, 0.47, 0.55, "refitting tabs that fell off the trend"),
                x_new, bounds=(m1.lb, m1.ub), x_scale="jac",
                max_nfev=min(max_nfev, 300), verbose=2 if verbose else 0)
            k_all = m1.rates_all(r1.x)
            k = k_all[0]
            cov1, kerr_all, kerrp_all = _k_errors(r1, k_all)
            k_err, k_err_post = kerr_all[0], kerrp_all[0]
            rmse, noise_hf, misfit = _misfit(m1, r1.x)
            if pop_free:
                for j in range(1, m1.nP):
                    idxs = [m1.index[f"lnK[{j}][{i}]"] for i in range(m1.nT)]
                    lnK[j] = np.array([r1.x[q] for q in idxs])
                    lnK_err[j] = np.array([np.sqrt(max(cov1[q, q], 0.0))
                                           for q in idxs])
            keep_all, constrained_all = _gate_all(k_all, kerr_all, kerrp_all,
                                                  misfit)
            keep, constrained = keep_all[0], constrained_all[0]
            if verbose:
                print("  rescued from the trend: "
                      + ", ".join(f"{m1.T[i]:.0f} K" for i in rescued))

    # Identifiability is per quantity, not per tab.  Deep in fast exchange
    # the line is a single Lorentzian whose width k and 1/T2 can supply
    # interchangeably, so k is not measurable there -- but the line sits at
    # the population-weighted mean shift, so the populations are measured
    # *better* there than anywhere else.  Dropping such a tab from everything
    # throws away the best information about K, and those tabs are also the
    # ones furthest from 50:50 and furthest out in 1/T, so they carry most of
    # the van 't Hoff leverage.
    # Only worth extending when the populations are actually being fitted.
    # With equal (or fixed) populations a fast-exchange tab carries nothing
    # the analysis wants, so adding it would only put more free 1/T2 and
    # offset parameters into an already ill-conditioned fit.
    # K is MEASURED only where the lines are resolved: there it comes from
    # the peak intensities and needs no extrapolation of anything.  Once they
    # merge, the population and the extrapolated site shifts trade against
    # each other, and the answer wanders with the starting point (0.335,
    # 0.356, 0.398 for a true 0.405 on the test file, same data each time).
    # So the ground-state law is determined from the resolved tabs alone and
    # K at the merged ones follows from it -- a smooth two-parameter
    # extrapolation in 1/T instead of a shaky one in the shifts.  Those tabs
    # are then used for the RATE, but they are no longer independent
    # measurements of K and must not be shown as such.
    resolved = ~m1._merged_tabs()
    # A tab can be fine for k and wrong for K (a baseline artefact under one
    # line changes the intensity ratio, not the width), so K has its own
    # kill list: excluded from the van 't Hoff regression and from the law
    # that pins K at the merged tabs, still plotted as killed.
    kill_vh_set = {round(float(t), 3) for t in (killed_vh or [])}
    vh_killed_mask = np.array([round(float(t), 3) in kill_vh_set
                               for t in m1.T])
    keep_pop = (((~killed_mask) & (~vh_killed_mask) & resolved)
                if pop_free else keep.copy())
    if pop_free and keep_pop.sum() < 3:
        keep_pop = (~killed_mask)
        resolved = np.ones(m1.nT, dtype=bool)
    if pop_free and (~keep_all).any():
        # Re-derive ln K holding the unusable rates fixed, so its error
        # reports what this spectrum actually says about the populations
        # instead of inheriting the k / 1-T2 singularity.
        # Both of that tab's observables are two-fold ambiguous: the WIDTH
        # between k and 1/T2, and the POSITION between the populations and
        # the rigid referencing offset.  Conditioning on the rate alone
        # leaves the second, so ln K still looks unmeasurable.  Condition on
        # the offset too: the statement being made is "given that this
        # spectrum is referenced as well as the others, here is what its line
        # position says about K", which is what a chemist reading the peak
        # position assumes anyway.
        fixed = []
        for i in range(m1.nT):
            for p_ in range(P):
                if not keep_all[p_, i]:
                    fixed.append(m1.index[m1._kname(p_, i)])
            if not keep_all[:, i].all() and f"shift_off[{i}]" in m1.index:
                fixed.append(m1.index[f"shift_off[{i}]"])
        cov_c = _covariance_given(r1, n_data, r1.x.size, fixed,
                                  gauge=m1.gauge_directions(),
                                  n_prior=m1.n_prior_rows())
        for j in sorted(lnK):
            for i in range(m1.nT):
                if keep_all[:, i].all():
                    continue
                q = m1.index[f"lnK[{j}][{i}]"]
                v = cov_c[q, q]
                if np.isfinite(v) and v >= 0:
                    lnK_err[j][i] = float(np.sqrt(v))
    # The population set is every tab the experimenter has not rejected.
    # Gating on the reported ln K error would not work: at a fast-exchange tab
    # both observables are two-fold ambiguous -- the width between k and
    # 1/T2, the position between the populations and the referencing offset --
    # so marginalising over all of it makes ln K look unmeasurable even where
    # it is accurate to 0.02.  The errors used here condition on the rate and
    # the offset (see above), and the remaining clip is only a guard against
    # a pathological value, not a working part of the estimate.
    if pop_free:
        for j in sorted(lnK):
            e = lnK_err[j]
            good = e[np.isfinite(e) & (e > 0)]
            hi = 100.0 * float(np.median(good)) if good.size else 1.0
            lnK_err[j] = np.clip(np.where(np.isfinite(e), e, hi), 1e-4, hi)

    dropped = [str(m1.T[i]) for i in range(m1.nT) if not keep[i]]
    if verbose and dropped:
        print(f"  excluded from the Eyring analysis (k not identifiable): "
              f"{', '.join(dropped)} K")

    outliers = _eyring_outliers(m1.T, k, k_err, keep)
    # A point a factor of 1.3 off the line is the experimenter's call and is
    # only reported.  A point a factor of 10 or more off it is not a rate:
    # in the slow limit exchange adds a few hundredths of a hertz to a
    # two-hertz line, the fit has nothing to measure, and it returns whatever
    # trade against 1/T2 happened to fit the noise -- 6.4 s-1 between
    # neighbours at 0.0 and 0.74 on real data, which then wrecks the linear
    # regression while the global fit shrugs it off.  Arrhenius does not do
    # that, so those are excluded outright.
    auto_out = [i for i, fac in outliers if fac >= 10.0 and keep[i]
                and round(float(m1.T[i]), 3) not in force_set]
    for i in auto_out:
        keep[i] = False
        keep_all[0, i] = False
    if auto_out:
        outliers = _eyring_outliers(m1.T, k, k_err, keep)
    if verbose and outliers:
        print("  off the Eyring line: "
              + ", ".join(f"{m1.T[i]:.0f} K (x{f:.1f})" for i, f in outliers))

    # a rate that needed the prior is quoted with the error that reflects it
    def _eyring_all(k_a, e_a, ep_a, keep_a, con_a):
        out = []
        for p_ in range(P):
            eu = np.where(con_a[p_], ep_a[p_], e_a[p_])
            out.append(eyring_regression(m1.T[keep_a[p_]],
                                         k_a[p_][keep_a[p_]],
                                         eu[keep_a[p_]],
                                         weighting=eyring_weighting))
        return out

    lins = _eyring_all(k_all, kerr_all, kerrp_all, keep_all, constrained_all)
    lin = lins[0]

    vh_lin = []
    for j in sorted(lnK):
        ok = keep_pop & np.isfinite(lnK_err[j])
        if ok.sum() < 3:
            ok = keep
        res = vant_hoff_regression(m1.T[ok], lnK[j][ok], lnK_err[j][ok],
                                   pair=f"{m1.species_labels[0]}->"
                                        f"{m1.species_labels[j]}")
        res.lnK, res.lnK_err = lnK[j], lnK_err[j]
        # which tabs went into THIS regression -- not the same set as the
        # Eyring analysis, and the plot must not filter by that one
        res.used = np.asarray(ok, dtype=bool)
        res.measured = np.asarray(resolved & ~killed_mask, dtype=bool)
        vh_lin.append(res)

    # ---- K at the merged tabs comes from the law, not from their shape ---
    # Where the lines have merged the population and the extrapolated site
    # shifts trade against each other and the fit wanders.  The ground-state
    # law is already pinned by the resolved tabs, where K is read from
    # intensities with nothing extrapolated, so use it: fix ln K at the
    # merged tabs to what it predicts and refit.  That leaves k and 1/T2 as
    # the only free parameters there, which is what those spectra can
    # actually tell us.
    pinned_lnK = np.zeros(m1.nT, dtype=bool)
    if pop_free and (~resolved).any() and vh_lin:
        changed = False
        for j, res in enumerate(vh_lin, start=1):
            for i in range(m1.nT):
                if resolved[i] or killed_mask[i]:
                    continue
                key = f"lnK[{j}][{i}]"
                if key not in m1.index:
                    continue
                q = m1.index[key]
                val = float(-res.dH * 1000.0 / (R_GAS * m1.T[i])
                            + res.dS / R_GAS)
                val = float(np.clip(val, -12.0, 12.0))
                m1.lb[q], m1.ub[q] = val - 1e-9, val + 1e-9
                r1.x[q] = val
                pinned_lnK[i] = True
                changed = True
        if changed:
            _say(0.60, "refitting with K from the van 't Hoff law")
            # warm start from the converged fit; this only has to settle the
            # few tabs whose K just changed, so it must not be allowed to run
            # a full optimisation again
            r1 = least_squares(m1.residuals, r1.x, bounds=(m1.lb, m1.ub),
                               x_scale="jac", max_nfev=min(max_nfev, 400),
                               verbose=2 if verbose else 0)
            k_all = m1.rates_all(r1.x)
            k = k_all[0]
            cov1, kerr_all, kerrp_all = _k_errors(r1, k_all)
            k_err, k_err_post = kerr_all[0], kerrp_all[0]
            rmse, noise_hf, misfit = _misfit(m1, r1.x)
            # With K pinned and the offset pinned, a merged tab has only k
            # and 1/T2 free, and the smoothness prior ties 1/T2 to its
            # neighbours.  That is a different fit from the one the gate
            # judged, so judge it again -- otherwise the rate is discarded on
            # the strength of a degeneracy that no longer exists.
            keep_all, constrained_all = _gate_all(k_all, kerr_all, kerrp_all,
                                                  misfit)
            keep, constrained = keep_all[0], constrained_all[0]
            dropped = [str(m1.T[i]) for i in range(m1.nT) if not keep[i]]
            outliers = _eyring_outliers(m1.T, k, k_err, keep)
            # A point a factor of 1.3 off the line is the experimenter's call and is
            # only reported.  A point a factor of 10 or more off it is not a rate:
            # in the slow limit exchange adds a few hundredths of a hertz to a
            # two-hertz line, the fit has nothing to measure, and it returns whatever
            # trade against 1/T2 happened to fit the noise -- 6.4 s-1 between
            # neighbours at 0.0 and 0.74 on real data, which then wrecks the linear
            # regression while the global fit shrugs it off.  Arrhenius does not do
            # that, so those are excluded outright.
            auto_out = [i for i, fac in outliers if fac >= 10.0 and keep[i]
                        and round(float(m1.T[i]), 3) not in force_set]
            for i in auto_out:
                keep[i] = False
                keep_all[0, i] = False
            if auto_out:
                outliers = _eyring_outliers(m1.T, k, k_err, keep)
            lins = _eyring_all(k_all, kerr_all, kerrp_all, keep_all,
                               constrained_all)
            lin = lins[0]
            if verbose:
                print(f"  after fixing K from the van 't Hoff law: "
                      f"{int(keep.sum())}/{m1.nT} tabs carry a rate")
            for j in sorted(lnK):
                idxs = [m1.index[f"lnK[{j}][{i}]"] for i in range(m1.nT)]
                lnK[j] = np.array([r1.x[q] for q in idxs])
                lnK_err[j] = np.array([np.sqrt(max(cov1[q, q], 0.0))
                                       for q in idxs])
            # A pinned parameter has no gradient, so the covariance says
            # nothing about it.  Its uncertainty is the law's, propagated:
            #   lnK = -dH0/(R T) + dS0/R
            for j, res in enumerate(vh_lin, start=1):
                for i in range(m1.nT):
                    if not pinned_lnK[i]:
                        continue
                    g = np.array([-1000.0 / (R_GAS * m1.T[i]), 1.0 / R_GAS])
                    v = float(g @ np.asarray(res.cov) @ g)
                    lnK_err[j][i] = float(np.sqrt(max(v, 0.0)))
                res.lnK, res.lnK_err = lnK[j], lnK_err[j]

    # ---- stage 2: global fit with dH!, dS! as shared parameters ----------
    # The model covers the union: tabs that determine k, plus tabs that
    # determine only the populations.  A fast-exchange tab adds no constraint
    # on dH!/dS! (its width is degenerate with 1/T2, so the fit absorbs
    # whatever the Eyring line predicts) while pinning dH0/dS0 through the
    # position of its averaged line.  ``used_mask`` still marks only the tabs
    # whose rate is meaningful, so the Eyring analysis is unchanged.
    keep_any = keep_all.any(axis=0)
    idx = np.flatnonzero(keep_any | keep_pop | (resolved & ~killed_mask)
                         if pop_free else keep_any)
    m2 = RegionModel(spec, [temps[i] for i in idx],
                     [ppm_list[i] for i in idx], [y_list[i] for i in idx],
                     None if sigma is None else np.asarray(sigma)[idx],
                     mode="eyring", t_index=idx,
                     pop_mode="thermo" if pop_free else None)
    th2 = m2.p0.copy()
    for p_ in range(P):
        for nm, v in ((m2._hname(p_), lins[p_].dH),
                      (m2._sname(p_), lins[p_].dS)):
            q = m2.index[nm]
            th2[q] = np.clip(v, m2.lb[q], m2.ub[q])
    for name in m2.pnames:                      # carry over shared parameters
        if name.startswith(("dH_act", "dS_act", "log10R2", "dH_rel", "dS_rel",
                            "shift_off", "gauss_fwhm[")):
            continue
        if name in m1.index:
            th2[m2.index[name]] = r1.x[m1.index[name]]
    for n, res in enumerate(vh_lin, start=1):   # seed dH0 / dS0
        for nm, v in ((f"dH_rel[{n}]", res.dH), (f"dS_rel[{n}]", res.dS)):
            if nm in m2.index:
                th2[m2.index[nm]] = float(np.clip(v, m2.lb[m2.index[nm]],
                                                  m2.ub[m2.index[nm]]))
    if spec.fit_shift_offset:                  # per-tab offsets re-index too
        # Seed the RAW parameter, not _offsets(): that returns the offsets
        # after the constant and linear-in-T components have been projected
        # out, which is a different quantity.  Feeding it back in would
        # project twice -- and over a different set of tabs, since stage two
        # drops the ones with no rate information -- and a projection residual
        # can be about twice the bound on the raw value, so the seed could
        # land outside its own bounds and least_squares would refuse to start.
        for new, old in enumerate(idx):
            dst, src = f"shift_off[{new}]", f"shift_off[{old}]"
            if dst in m2.index and src in m1.index:
                th2[m2.index[dst]] = float(np.clip(
                    r1.x[m1.index[src]], m2.lb[m2.index[dst]],
                    m2.ub[m2.index[dst]]))

    if spec.r2_mode == "per_temperature":       # per-T R2 needs re-indexing
        for new, old in enumerate(idx):
            th2[m2.index[f"log10R2[{new}]"]] = r1.x[m1.index[f"log10R2[{old}]"]]
    if getattr(spec, "gauss_per_tab", False):    # so does a per-tab Gaussian
        for new, old in enumerate(idx):
            dst, src = f"gauss_fwhm[{new}]", f"gauss_fwhm[{old}]"
            if dst in m2.index and src in m1.index:
                th2[m2.index[dst]] = r1.x[m1.index[src]]
    else:
        for nm in ("log10R2", "log10R2_scale"):
            if nm in m1.index and nm in m2.index:
                th2[m2.index[nm]] = r1.x[m1.index[nm]]
    _say(0.65, "global fit with shared dH!, dS!")
    r2 = least_squares(
        _tracked(m2, 0.65, 0.94, "global fit with shared dH!, dS!"),
        th2, bounds=(m2.lb, m2.ub), x_scale="jac", max_nfev=max_nfev,
        verbose=2 if verbose else 0)
    _say(0.95, "collecting results")
    cov2 = _covariance(r2, n_data, r2.x.size,
                       gauge=m2.gauge_directions(),
                       n_prior=m2.n_prior_rows())
    globs = []
    for p_ in range(P):
        ih_, is__ = m2.index[m2._hname(p_)], m2.index[m2._sname(p_)]
        cov_act = np.array([[cov2[ih_, ih_], cov2[ih_, is__]],
                            [cov2[is__, ih_], cov2[is__, is__]]])
        dH, dS = r2.x[ih_], r2.x[is__]
        dG298, e298 = _dg_stats(dH, dS, cov_act, 298.15)
        Tb = _t_min_variance(cov_act, m2.T.min(), m2.T.max())
        dGb, eb = _dg_stats(dH, dS, cov_act, Tb)
        globs.append(EyringResult(
            dH, dS, cov_act, dG298, e298, Tb, dGb, eb,
            source="global lineshape fit (shared dH!, dS!)"
                   + (f", process {p_ + 1}" if P > 1 else "")))
    glob = globs[0]
    ih, is_ = m2.index[m2._hname(0)], m2.index[m2._sname(0)]

    vh_glob, rev = [], None
    for j in range(1, m2.nP):
        if f"dH_rel[{j}]" not in m2.index:
            continue
        a, b = m2.index[f"dH_rel[{j}]"], m2.index[f"dS_rel[{j}]"]
        cv = np.array([[cov2[a, a], cov2[a, b]], [cov2[b, a], cov2[b, b]]])
        dH0, dS0 = r2.x[a], r2.x[b]
        g298, ge298 = _dg_stats(dH0, dS0, cv, 298.15)
        Tb0 = _t_min_variance(cv, m2.T.min(), m2.T.max())
        gb, gbe = _dg_stats(dH0, dS0, cv, Tb0)
        res = ThermoResult(f"{m2.species_labels[0]}->{m2.species_labels[j]}",
                           dH0, dS0, cv, g298, ge298, Tb0, gb, gbe,
                           source="global lineshape fit (shared dH0, dS0)")
        if j - 1 < len(vh_lin):
            res.lnK, res.lnK_err = vh_lin[j - 1].lnK, vh_lin[j - 1].lnK_err
            res.used = getattr(vh_lin[j - 1], "used", None)
            res.measured = getattr(vh_lin[j - 1], "measured", None)
        vh_glob.append(res)

        # reverse barrier, only meaningful for the exchange reference pair
        if spec.ref_pair == (0, j):
            cross = np.array([[cov2[ih, a], cov2[ih, b]],
                              [cov2[is_, a], cov2[is_, b]]])
            rev = reverse_activation(glob, res, m2.T.min(), m2.T.max(), cross)

    diag = {
        "K_from_vant_hoff_K": [float(m1.T[i]) for i in range(m1.nT)
                               if pinned_lnK[i]],
        "rate_constrained_by_prior_K": [float(m1.T[i])
                                       for i in range(m1.nT)
                                       if constrained[i]],
        "forced_temperatures_K": [float(t) for t in m1.T
                                  if round(float(t), 3) in force_set],
        "killed_temperatures_K": [float(m1.T[i])
                                  for i in range(m1.nT) if user_killed_mask[i]],
        "vh_killed_temperatures_K": [float(m1.T[i]) for i in range(m1.nT)
                                     if vh_killed_mask[i]],
        "no_signal_temperatures_K": no_signal_T,
        "unfittable_temperatures_K": unfittable_T,
        "r2_capped": [{"T": float(m1.T[i]), "from": a, "to": b}
                      for a, b, i in capped],
        "misfit_ratio": [float(v) for v in misfit],
        "max_misfit": float(np.nanmax(misfit)) if misfit.size else float("nan"),
        "noise_from_residual": [float(v) for v in noise_hf],
        "outlier_temperatures_K": [float(m1.T[i]) for i, _ in outliers],
        "auto_excluded_outliers_K": [float(m1.T[i]) for i in auto_out],
        "rescued_temperatures_K": [float(m1.T[i]) for i in rescued],
        "outlier_factors": [float(f) for _, f in outliers],
        "temperatures_used_K": m2.T.tolist(),
        "temperatures_excluded_K": [float(x) for x in dropped],
        "max_rel_k_err": max_rel_k_err,
        "n_data": n_data,
        "n_par_independent": int(r1.x.size),
        "n_par_global": int(r2.x.size),
        "chi2_independent": float(2 * r1.cost),
        "chi2_global": float(2 * r2.cost),
        "coalescence_reached": bool(np.any(k[keep] >= _kc(spec))),
        "coalescence_passed": bool(np.any(k[keep] >= 2.0 * _kc(spec))),
        "slow_limit_reached": bool(np.any(k[keep] <= 0.5 * _kc(spec))),
        "k_max_over_kc": float(np.max(k[keep]) / _kc(spec)) if keep.any()
        else float("nan"),
        "kc_estimate": _kc(spec),
    }
    diag["n_processes"] = P
    # The error a tab's rate is quoted with.  Where the data alone fix k it
    # is the data-only error; where the tab was accepted only because the
    # 1/T2 smoothness prior broke the k / 1/T2 degeneracy (fast exchange:
    # one linewidth, two parameters) the data-only error is meaningless --
    # thousands of times k -- and the prior-included error is what the fit
    # actually knows.  Everything downstream (plots, weighted regressions,
    # the error budget, the link) uses this one; the data-only error stays
    # available as k_err_data.
    kerr_eff_all = np.where(constrained_all, kerrp_all, kerr_all)
    k_err_eff = kerr_eff_all[0]
    fit = RegionFit(m2, r1.x, m1, m1.T, keep, k, k_err_eff, r2.x, lin, glob,
                    rmse, diag, vh_lin, vh_glob, rev)
    fit.k_err_data = k_err
    fit.constrained = constrained_all[0]
    fit.procs = [{
        "pairs": (m1.processes[p_] if m1.processes else None),
        "k": k_all[p_], "k_err": kerr_eff_all[p_], "k_err_data": kerr_all[p_],
        "k_err_post": kerrp_all[p_],
        "used": keep_all[p_], "constrained": constrained_all[p_],
        "eyring_linear": lins[p_], "eyring_global": globs[p_],
    } for p_ in range(P)]
    return fit


def _fit_killed_tab(fit, i_orig, T, ppm, y, sigma_i, max_nfev=4000,
                    max_rel_k_err=1.0):
    """Fit one killed spectrum on its own, so that it can still be shown.

    Everything the spectra share -- the site shifts and their drift, the
    Gaussian width, the couplings, a common 1/T2 -- is held at the values the
    retained spectra gave.  Only what belongs to this spectrum is fitted: its
    rate(s), its own 1/T2 (tied to its retained neighbours' as in the region
    fit), a rigid shift and, where they are fitted, its populations: the
    spectrum is treated as if it alone were put back, with the others frozen.
    Nothing flows the other way: the fit of the retained spectra is finished
    before this is called, and nothing here changes it.

    Returns (model, theta, info); ``info`` holds this spectrum's numbers in
    the form the region fit keeps them.
    """
    m1, th1 = fit.model_independent, fit.theta_independent
    spec = m1.spec
    pop_free = spec.population_model in ("thermo", "free")
    Tk = float(T)
    mk = RegionModel(spec, [Tk], [ppm], [y],
                     None if sigma_i is None else [float(sigma_i)],
                     mode="independent", t_index=[int(i_orig)],
                     pop_mode="free" if pop_free else None)
    # the sites are held, so nothing else describes this spectrum's rigid
    # shift: its offset is used as it is (see RegionModel._offsets)
    mk._raw_offsets = True
    P = mk.n_proc
    own = {"log10R2[0]", "shift_off[0]", "gauss_fwhm[0]"}
    own |= {mk._kname(p_, 0) for p_ in range(P)}
    own |= {nm for nm in mk.pnames
            if nm.startswith("lnK[") and nm.endswith("][0]")}
    is_own = np.array([nm in own for nm in mk.pnames])

    x = mk.p0.copy()
    for q, nm in enumerate(mk.pnames):             # what the spectra share
        if nm not in own:
            x[q] = th1[m1.index[nm]]

    def put(name, v):
        if name in mk.index and v is not None and np.isfinite(v):
            q = mk.index[name]
            x[q] = float(np.clip(v, mk.lb[q], mk.ub[q]))

    # starting values: the Eyring line of the retained spectra for the rate,
    # the nearest retained spectrum for the linewidth, their van 't Hoff line
    # for the populations
    near = int(np.argmin(np.abs(np.asarray(m1.T, float) - Tk)))
    for p_ in range(P):
        g = fit.procs[p_]["eyring_global"] if fit.procs else fit.eyring_global
        kg = float(eyring_k(Tk, g.dH, g.dS))
        put(mk._kname(p_, 0), np.log10(kg) if np.isfinite(kg) and kg > 0 else None)
    for nm in ("log10R2", "gauss_fwhm"):
        if f"{nm}[{near}]" in m1.index:
            put(f"{nm}[0]", th1[m1.index[f"{nm}[{near}]"]])
    put("shift_off[0]", 0.0)
    for j in range(1, mk.nP):
        v = None
        vg = (fit.vant_hoff_global[j - 1]
              if j - 1 < len(fit.vant_hoff_global or []) else None)
        if vg is not None and np.isfinite(vg.dH) and np.isfinite(vg.dS):
            v = -(vg.dH * 1000.0 - Tk * vg.dS) / (R_GAS * Tk)
        elif f"lnK[{j}][{near}]" in m1.index:
            v = th1[m1.index[f"lnK[{j}][{near}]"]]
        put(f"lnK[{j}][0]", v)

    qs = [q for q in range(x.size)
          if is_own[q] and mk.ub[q] - mk.lb[q] > 1e-6]

    # Its own 1/T2 is tied to that of the retained spectra next to it, the
    # way the region fit ties neighbours (RegionModel._r2_smoothness): where
    # exchange broadening is large k and 1/T2 supply the same width, and a
    # spectrum left to itself splits it arbitrarily -- its rate would then
    # say nothing about why it was killed.
    prior = []                         # (index, log10 1/T2 of a neighbour, scale)
    w = getattr(spec, "r2_smoothness", 0.004)
    if (spec.r2_mode == "per_temperature" and w and w > 0
            and "log10R2[0]" in mk.index):
        tabs = [int(t) for t in m1._Tidx]      # loaded-spectrum numbers
        below = [j for j, t in enumerate(tabs) if t < i_orig]
        above = [j for j, t in enumerate(tabs) if t > i_orig]
        for j in below[-1:] + above[:1]:
            prior.append((mk.index["log10R2[0]"],
                          float(th1[m1.index[f"log10R2[{j}]"]]),
                          w * max(abs(float(m1.T[j]) - Tk), 1e-6)))

    def resid(th):
        r_ = mk.residuals(th)
        if prior:
            r_ = np.concatenate(
                [r_, [(th[q] - v) / sc for q, v, sc in prior]])
        return r_

    def solve(start):
        start = np.clip(start, mk.lb, mk.ub)
        start[~is_own] = x[~is_own]

        def f(sub, base=start):
            th = base.copy()
            th[qs] = sub
            return resid(th)

        r = least_squares(f, start[qs], bounds=(mk.lb[qs], mk.ub[qs]),
                          x_scale="jac", max_nfev=max_nfev)
        th = start.copy()
        th[qs] = r.x
        return r, th

    # two starts -- the trend of the retained spectra, and a scan of the rate
    # (and linewidth) over its whole range -- then one more look for a better
    # minimum around the winner, as the region fit does for its own spectra
    r, th = min((solve(x), solve(_multistart_k(mk, x))),
                key=lambda c: c[0].cost)
    thb = np.clip(_multistart_k(mk, th, n_grid=81, local_r2=True), mk.lb, mk.ub)
    thb[~is_own] = x[~is_own]
    if 0.5 * float(np.sum(resid(thb) ** 2)) < r.cost * 0.999:
        rb, thb = solve(thb)
        if rb.cost < r.cost:
            r, th = rb, thb

    # two errors, as for the retained spectra: from this spectrum's data
    # alone, and with the tie to the neighbours' 1/T2 counted in.  The first
    # is the one shown unless it says the rate is undetermined (deep in fast
    # exchange it is thousands of times k), where the second is what is known.
    n_res = int(np.size(y)) + len(prior)
    cov = _covariance(r, n_res, len(qs), n_prior=len(prior))
    cov_p = _covariance(r, n_res, len(qs)) if prior else cov
    pos = {q: a for a, q in enumerate(qs)}

    def err(q, c=None):
        c = cov if c is None else c
        if q not in pos:
            return 0.0
        v = c[pos[q], pos[q]]
        return float(np.sqrt(max(v, 0.0))) if np.isfinite(v) else float("inf")

    k = mk.rates_all(th)[:, 0]
    kq = [mk.index[mk._kname(p_, 0)] for p_ in range(P)]
    k_err_data = np.array([k[p_] * np.log(10) * err(kq[p_]) for p_ in range(P)])
    k_err_post = np.array([k[p_] * np.log(10) * err(kq[p_], cov_p)
                           for p_ in range(P)])
    with np.errstate(divide="ignore", invalid="ignore"):
        loose = ~(k_err_data <= max_rel_k_err * k)
    k_err = np.where(loose, k_err_post, k_err_data)
    rmse, noise, misfit = _misfit(mk, th)
    lnK = {}
    for j in range(1, mk.nP):
        nm = f"lnK[{j}][0]"
        if nm in mk.index:
            lnK[j] = (float(th[mk.index[nm]]), err(mk.index[nm]))
    info = {"k": k, "k_err": k_err, "k_err_data": k_err_data,
            "k_err_post": k_err_post, "rmse": float(rmse[0]),
            "noise": float(noise[0]), "misfit": float(misfit[0]), "lnK": lnK}
    return mk, th, info


def fit_region(spec: RegionSpec, temps, ppm_list, y_list, sigma=None,
               verbose=True, max_nfev=4000, max_rel_k_err=1.0,
               min_temperatures=4, killed=None, forced=None,
               progress=None, eyring_weighting="ols",
               killed_vh=None) -> RegionFit:
    """Two-stage fit of a region (see :func:`_fit_region_core` for the fit).

    ``killed`` lists temperatures the user has rejected by hand.  Killing a
    spectrum is the same as removing it from the input: the killed spectra
    are taken out before anything is fitted, so the shifts, their drift, the
    Gaussian width, the linewidths, every starting value and every result of
    the others are exactly what the same data without those spectra give.
    (They used to stay in the tab-by-tab stage, where the spectra share
    those parameters: on real data the same six spectra then gave dH! 19.17
    with two colder ones killed and 18.98 with the two removed from the
    workbook -- two minima of chi-square, reached from different starts.)

    A killed spectrum is fitted afterwards, on its own, with what the
    spectra share held at the values of the retained ones, so that its rate
    and lineshape can still be shown and the decision reconsidered.

    ``killed_vh`` is a different thing: it takes one K out of the van 't
    Hoff analysis and leaves the spectrum, and its rate, in the fit.
    """
    kill_set = {round(float(t), 3) for t in (killed or [])}
    dead = [i for i, t in enumerate(temps) if round(float(t), 3) in kill_set]
    if not dead:
        return _fit_region_core(
            spec, temps, ppm_list, y_list, sigma, verbose=verbose,
            max_nfev=max_nfev, max_rel_k_err=max_rel_k_err,
            min_temperatures=min_temperatures, killed=None, forced=forced,
            progress=progress, eyring_weighting=eyring_weighting,
            killed_vh=killed_vh)

    nT = len(temps)
    dead_set = set(dead)
    kept = [i for i in range(nT) if i not in dead_set]
    if len(kept) < 2:
        raise ValueError(
            "too few temperatures left after removing the points you "
            "killed -- revive one by double-clicking it on the Eyring plot")

    # ---- the retained spectra, exactly as if the others were not there ----
    core_spec = copy.deepcopy(spec)
    r2_all = None
    if spec.r2_fixed is not None and np.size(spec.r2_fixed) == nT:
        r2_all = np.array(spec.r2_fixed, dtype=float)
        core_spec.r2_fixed = r2_all[kept].copy()
    sig_all = None if sigma is None else np.asarray(sigma, float)
    fit = _fit_region_core(
        core_spec, [temps[i] for i in kept], [ppm_list[i] for i in kept],
        [y_list[i] for i in kept],
        None if sig_all is None else sig_all[kept], verbose=verbose,
        max_nfev=max_nfev, max_rel_k_err=max_rel_k_err,
        min_temperatures=min_temperatures, killed=None, forced=forced,
        progress=((lambda f, msg: progress(0.92 * f, msg)) if progress
                  else None),
        eyring_weighting=eyring_weighting, killed_vh=killed_vh)

    # ---- back to the numbering of the loaded spectra ----------------------
    m1, m2 = fit.model_independent, fit.model
    cs = m1.spec
    capped_extra = []
    if r2_all is not None and cs.r2_fixed is not None:
        full = r2_all.copy()
        full[kept] = np.asarray(cs.r2_fixed, float)
        if cs.r2_mode == "reference":       # the cap, for the killed ones too
            for i in dead:
                r2_max = np.pi * _observed_fwhm_hz(ppm_list[i], y_list[i],
                                                   cs.spectrometer_mhz)
                if np.isfinite(r2_max) and full[i] > r2_max:
                    capped_extra.append({"T": float(temps[i]),
                                         "from": float(full[i]),
                                         "to": float(r2_max)})
                    full[i] = r2_max
        for mm in (m1, m2):
            mm.spec.r2_fixed = full
        spec.r2_fixed = full
    # the models look their reference 1/T2 up by loaded-spectrum index, and
    # everything that draws a fit maps the global model back through it
    m1._Tidx = [int(i) for i in kept]
    m2._Tidx = [int(kept[j]) for j in m2._Tidx]
    if spec.t_ref is None:
        spec.t_ref = cs.t_ref

    # ---- the killed spectra, each on its own, for display only ------------
    killed_fits, info = {}, {}
    for n, i in enumerate(dead):
        if progress:
            progress(0.92 + 0.07 * n / len(dead),
                     f"the killed spectrum at {float(temps[i]):g} K, on its own")
        mk, thk, inf = _fit_killed_tab(
            fit, i, temps[i], ppm_list[i], y_list[i],
            None if sig_all is None else sig_all[i], max_nfev=max_nfev,
            max_rel_k_err=max_rel_k_err)
        killed_fits[i] = (mk, thk)
        info[i] = inf

    kept_a = np.asarray(kept, dtype=int)
    n_kept = len(kept)

    def spread(a, fill, dtype=float):
        out = np.full(nT, fill, dtype=dtype)
        out[kept_a] = np.asarray(a)
        return out

    def with_dead(a, key, p_=None):
        out = spread(a, np.nan)
        for i in dead:
            v = info[i][key]
            out[i] = v if p_ is None else v[p_]
        return out

    fit.theta_independent_T = np.asarray(temps, dtype=float)
    fit.used_mask = spread(fit.used_mask, False, bool)
    fit.k_per_T = with_dead(fit.k_per_T, "k", 0)
    fit.k_err = with_dead(fit.k_err, "k_err", 0)
    fit.k_err_data = with_dead(fit.k_err_data, "k_err_data", 0)
    fit.constrained = spread(fit.constrained, False, bool)
    fit.rmse = with_dead(fit.rmse, "rmse")
    for p_, pr in enumerate(fit.procs):
        for key in ("k", "k_err", "k_err_data", "k_err_post"):
            pr[key] = with_dead(pr[key], key, p_)
        for key in ("used", "constrained"):
            pr[key] = spread(pr[key], False, bool)
    for lst in (fit.vant_hoff_linear, fit.vant_hoff_global):
        for n, v in enumerate(lst or []):
            j = n + 1
            if getattr(v, "lnK", None) is not None and np.size(v.lnK) == n_kept:
                a = spread(v.lnK, np.nan)
                e = (spread(v.lnK_err, np.nan) if v.lnK_err is not None
                     else None)
                for i in dead:
                    if j in info[i]["lnK"]:
                        a[i] = info[i]["lnK"][j][0]
                        if e is not None:
                            e[i] = info[i]["lnK"][j][1]
                v.lnK, v.lnK_err = a, e
            for attr in ("used", "measured"):
                u = getattr(v, attr, None)
                if u is not None and np.size(u) == n_kept:
                    setattr(v, attr, spread(u, False, bool))

    d = fit.diagnostics
    key3 = lambda t: round(float(t), 3)                         # noqa: E731
    d["killed_temperatures_K"] = [float(temps[i]) for i in dead]
    vhk = {key3(t) for t in (killed_vh or [])}
    d["vh_killed_temperatures_K"] = [float(t) for t in temps if key3(t) in vhk]
    excl = ({key3(t) for t in (d.get("temperatures_excluded_K") or [])}
            | {key3(temps[i]) for i in dead})
    d["temperatures_excluded_K"] = [float(t) for t in temps if key3(t) in excl]
    for key, src in (("misfit_ratio", "misfit"),
                     ("noise_from_residual", "noise")):
        if d.get(key) is not None and len(d[key]) == n_kept:
            d[key] = [float(v) for v in with_dead(d[key], src)]
    if capped_extra:
        d["r2_capped"] = list(d.get("r2_capped") or []) + capped_extra
    fit.tab_index = kept_a
    fit.killed_fits = killed_fits
    return fit


def _eyring_outliers(T, k, k_err, keep, z_max=4.0, min_factor=1.3):
    """Temperatures whose rate sits far off the Eyring line.

    The reference line is a Theil-Sen fit (median of the pairwise slopes) and
    the scale is a median absolute deviation, so neither the line nor the
    spread it is judged against can be dragged around by the very points
    being tested -- an ordinary least-squares seed is tilted by two outliers
    of opposite sign and then finds neither.

    Each point is judged against its own uncertainty as well as the common
    scatter.  Without that, the slow-exchange tabs -- where k is genuinely
    less precise -- get flagged for deviations their own error bars already
    cover, simply because the mid-range points are so tight.

    A point must also miss the line by at least ``min_factor`` in k, not just
    be statistically distinguishable from the others.  Once a genuine outlier
    is removed the remaining scatter can be very tight, and a purely relative
    test then flags points that are a few per cent out -- which is ordinary
    for a rate constant from a lineshape and not worth anyone's attention.

    Outliers are reported, never silently discarded: a point off the line can
    be a bad tab, a mis-recorded temperature, or a real change of mechanism,
    and that is the experimenter's call.

    Returns a list of (index, factor by which k misses the line).
    """
    idx = np.flatnonzero(keep & (np.asarray(k, float) > 0))
    if idx.size < 5:
        return []
    T = np.asarray(T, float)
    x = 1.0 / T[idx]
    y = np.log(np.asarray(k, float)[idx] / T[idx])

    slopes = []
    for i in range(x.size):
        for j in range(i + 1, x.size):
            if x[j] != x[i]:
                slopes.append((y[j] - y[i]) / (x[j] - x[i]))
    if not slopes:
        return []
    a = float(np.median(slopes))
    b = float(np.median(y - a * x))

    r = y - (a * x + b)
    scale = 1.4826 * float(np.median(np.abs(r - np.median(r))))
    # sigma of ln k is the relative error in k
    sig = np.clip(np.asarray(k_err, float)[idx] /
                  np.asarray(k, float)[idx], 0.0, 10.0)
    denom = np.sqrt(scale ** 2 + sig ** 2)
    denom[denom <= 0] = np.nan
    dev = np.abs(r - np.median(r))
    z = dev / denom
    hit = np.flatnonzero((np.nan_to_num(z) > z_max) &
                         (np.exp(dev) > min_factor))
    return [(int(idx[j]), float(np.exp(dev[j]))) for j in hit]


def _observed_fwhm_hz(ppm, y, sf):
    """Width of the tallest peak in a window, at half its height.

    Where the signals are resolved this is that line's width; where they have
    coalesced it is the width of the whole hump, which is large -- so a cap
    built on it binds only where it is meaningful.
    """
    y = np.asarray(y, float) - float(np.median(y))
    if y.size < 5 or y.max() <= 0:
        return np.inf
    i = int(np.argmax(y))
    half = y[i] / 2.0
    lo = i
    while lo > 0 and y[lo] > half:
        lo -= 1
    hi = i
    while hi < y.size - 1 and y[hi] > half:
        hi += 1
    return abs(float(ppm[hi] - ppm[lo])) * sf


def _cap_reference_r2(spec, ppm_list, y_list):
    """Never let the pinned 1/T2 exceed what the signal itself allows.

    Exchange only ever broadens a line, so the intrinsic width of an
    exchanging signal cannot be larger than its observed width.  A reference
    peak that happens to be broader than the signals being fitted therefore
    asks for something impossible, and the fit answers by driving k to zero.
    Capping restores a physically admissible model; it binds only in the
    slow-exchange tabs, which is exactly where the contradiction arises.
    Used only for exact pinning -- 'reference_scaled' fits a factor of its own.
    """
    if spec.r2_fixed is None:
        return spec, []
    r2 = np.array(spec.r2_fixed, dtype=float).copy()
    hit = []
    for i, (p, y) in enumerate(zip(ppm_list, y_list)):
        if i >= r2.size:
            break
        w = _observed_fwhm_hz(p, y, spec.spectrometer_mhz)
        r2_max = np.pi * w
        if np.isfinite(r2_max) and r2[i] > r2_max:
            hit.append((float(r2[i]), float(r2_max), i))
            r2[i] = r2_max
    spec.r2_fixed = r2
    return spec, hit


def _misfit(model, theta):
    """How badly the model fails to describe each spectrum.

    rmse of the residual divided by a robust estimate of the noise, so ~1
    means the model describes the data to within the noise.

    The noise is the median absolute deviation of the whole residual.  Signal
    occupies a minority of any sensible window, so the median is set by the
    baseline and reports the true noise whether the fit is good or hopeless --
    which is the point.  Two tempting alternatives are both wrong:

    - std(diff(residual))/sqrt(2) assumes uncorrelated noise.  Zero-filled or
      apodised spectra have smooth noise (lag-1 autocorrelation of 0.8 is
      ordinary) and this then reads several times too low, making an
      excellent fit look catastrophic.
    - measuring on the stretch where the *model* is flat fails exactly when
      the model is worst: a fit collapsed to a single line calls most of the
      window flat, the real peaks land in the noise estimate, and a hopeless
      fit reports a ratio near 1 -- the safety net switching itself off.
    """
    rmse, sigma = [], []
    for i in range(model.nT):
        fit, _ = model.predict(theta, i)
        r = model.y[i] - fit
        rmse.append(float(np.sqrt(np.mean(r ** 2))))
        mad = float(np.median(np.abs(r - np.median(r))))
        if mad > 0:
            sigma.append(1.4826 * mad)
        else:
            d = np.diff(r)
            sigma.append(float(np.std(d) / np.sqrt(2.0)) if d.size else np.nan)
    rmse = np.array(rmse)
    sigma = np.array(sigma)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(sigma > 0, rmse / sigma, np.nan)
    return rmse, sigma, ratio


def _kc(spec: RegionSpec):
    """Rough coalescence rate for the two most separated sites."""
    d = [s.shift_ppm for s in spec.sites]
    dnu = (max(d) - min(d)) * spec.spectrometer_mhz
    return float(np.pi * dnu / np.sqrt(2.0))


# --------------------------------------------------------------------------
# uncertainty beyond the fit
# --------------------------------------------------------------------------
def r2_sensitivity(fit, frac=0.10):
    """How much the activation parameters move if 1/T2 is wrong by ``frac``.

    In slow exchange the observed width is (1/T2 + k)/pi, so an error in the
    intrinsic linewidth is subtracted straight from k: when k is small
    compared with 1/T2, a few per cent on 1/T2 is tens of per cent on k.  Near
    and beyond coalescence the shape is dominated by the exchange itself and
    the same error hardly matters.  The consequence is not a wash -- it tilts
    the cold end of the Eyring plot much more than the hot end, so it biases
    the *slope*, which is dH!.

    A systematic error is assumed: the whole series wrong in the same
    direction, which is what a reference peak that relaxes differently from
    the signal, or a mis-set linewidth, actually does.  Each temperature's k
    is re-optimised at the perturbed linewidth with everything else fixed, and
    the Eyring regression repeated.
    """
    from scipy.optimize import minimize_scalar

    Tall = np.asarray(fit.theta_independent_T, float)
    # each loaded spectrum through its own tab-by-tab fit: the retained ones
    # in the region's model, a killed one in the fit made for it alone
    tabs = [fit.tab(i) for i in range(Tall.size)]
    keep = fit.used_mask
    out = {"frac": frac}

    def k_at(scale):
        ks = []
        for m, th, i in tabs:
            m._r2_extra = scale
            j = m.index[m._kname(0, i)]
            lk0 = th[j]

            def cost(lk):
                t = th.copy(); t[j] = lk
                fitv, _ = m.predict(t, i)
                return float(np.sum((m.y[i] - fitv) ** 2))

            r = minimize_scalar(cost, bounds=(max(lk0 - 1.5, m.lb[j]),
                                              min(lk0 + 1.5, m.ub[j])),
                                method="bounded",
                                options={"xatol": 1e-3, "maxiter": 40})
            ks.append(10.0 ** float(r.x))
            m._r2_extra = 1.0
        return np.array(ks)

    base = eyring_regression(Tall[keep], fit.k_per_T[keep])
    for tag, scale in (("hi", 1.0 + frac), ("lo", 1.0 - frac)):
        k = k_at(scale)
        reg = eyring_regression(Tall[keep], k[keep])
        out[tag] = {"dH": reg.dH, "dS": reg.dS, "dG_298": reg.dG_298,
                    "dG_best": delta_g(base.T_best, reg.dH, reg.dS),
                    "k_ratio": (k / fit.k_per_T).tolist()}
    out["dH_shift"] = max(abs(out["hi"]["dH"] - base.dH),
                          abs(out["lo"]["dH"] - base.dH))
    out["dS_shift"] = max(abs(out["hi"]["dS"] - base.dS),
                          abs(out["lo"]["dS"] - base.dS))
    out["dG_298_shift"] = max(abs(out["hi"]["dG_298"] - base.dG_298),
                              abs(out["lo"]["dG_298"] - base.dG_298))
    out["dG_best_shift"] = max(abs(out["hi"]["dG_best"] - base.dG_best),
                               abs(out["lo"]["dG_best"] - base.dG_best))
    out["T_best"] = base.T_best
    out["stat_dH_err"] = base.dH_err
    return out


def _line_by_means(x, y, shift):
    """The unweighted line y = a + b x through the means, written out so
    that the page runs the same arithmetic:  dH = -R b / 1000,
    dS = R (a - shift),  dG(298.15).  Returns the three as an array
    (kJ/mol, J/mol/K, kJ/mol)."""
    m = x.size
    mx = float(np.sum(x)) / m
    my = float(np.sum(y)) / m
    sxy = float(np.sum((x - mx) * (y - my)))
    sxx = float(np.sum((x - mx) ** 2))
    b = sxy / sxx
    a = my - b * mx
    dH = -R_GAS * b / 1000.0
    dS = R_GAS * (a - shift)
    return np.array([dH, dS, dH - 298.15 * dS / 1000.0])


def _propagate_T(T, y_of_T, shift, sigma_T_random, sigma_T_systematic, h=0.01):
    """First-order propagation of the thermocouple errors through the
    unweighted line: the derivative of (dH, dS, dG298) with respect to each
    temperature by a central difference of h kelvin, then

        var = (sum_i J_i)^2 s_sys^2 + sum_i J_i^2 s_rand^2,

    a common offset moving every point together and the random part each
    point on its own.  Deterministic, so the page, the figures and the
    report agree to the last digit; a Monte Carlo of the same model agrees
    with it to its sampling noise."""
    T = np.asarray(T, float)
    n = T.size
    if n < 3:
        return None
    J = np.zeros((n, 3))
    for i in range(n):
        Tp = T.copy()
        Tp[i] += h
        Tm = T.copy()
        Tm[i] -= h
        fp = _line_by_means(1.0 / Tp, y_of_T(Tp), shift)
        fm = _line_by_means(1.0 / Tm, y_of_T(Tm), shift)
        J[i] = (fp - fm) / (2.0 * h)
    var = ((J.sum(axis=0) * sigma_T_systematic) ** 2
           + (J ** 2).sum(axis=0) * sigma_T_random ** 2)
    return np.sqrt(var)


def temperature_uncertainty(fit: RegionFit, sigma_T_random=0.5,
                            sigma_T_systematic=1.0):
    """Propagate the thermocouple errors into dH!, dS!, dG!(298) and, when
    populations were fitted, into the van 't Hoff values.

    A *systematic* offset (the same for every tab, from an uncalibrated
    probe) and a *random* per-temperature scatter are applied to the
    measured temperatures and followed, to first order, through the
    unweighted Eyring line through the fitted rates.  This is normally the
    largest single contribution to the error in dS!.
    """
    msk = fit.used_mask
    v = (fit.vant_hoff_global or fit.vant_hoff_linear or [None])[0]
    lnK = lnK_msk = None
    if v is not None and getattr(v, "lnK", None) is not None:
        lnK = np.asarray(v.lnK, float)
        u = getattr(v, "used", None)
        lnK_msk = (np.asarray(u, bool) if u is not None
                   else np.ones_like(lnK, bool)) & np.isfinite(lnK)
    return thermometry_propagation(fit.theta_independent_T, fit.k_per_T, msk,
                                   lnK, lnK_msk, sigma_T_random,
                                   sigma_T_systematic)


def thermometry_propagation(T_all, k, k_mask, lnK, lnK_mask,
                            sigma_T_random=0.5, sigma_T_systematic=1.0):
    """The temperature propagation on any set of points: the Eyring line
    through the rates and, when populations were fitted, the van 't Hoff
    line through ln K.  Unweighted lines, since this asks how the *points*
    move with the thermometer, not how the fit weighs them."""
    T_all = np.asarray(T_all, float)
    k_mask = np.asarray(k_mask, bool) & (np.asarray(k, float) > 0)
    T0, k0 = T_all[k_mask], np.asarray(k, float)[k_mask]
    out = {"sigma_T_random": sigma_T_random,
           "sigma_T_systematic": sigma_T_systematic}
    sd = _propagate_T(T0, lambda T: np.log(k0 / T), np.log(K_B / H_PLANCK),
                      sigma_T_random, sigma_T_systematic)
    if sd is not None:
        out.update(sd_dH=float(sd[0]), sd_dS=float(sd[1]), sd_dG_298=float(sd[2]))
    if lnK is not None and lnK_mask is not None and int(np.sum(lnK_mask)) >= 3:
        Tv, yv = T_all[lnK_mask], np.asarray(lnK, float)[lnK_mask]
        sd = _propagate_T(Tv, lambda T: yv, 0.0, sigma_T_random, sigma_T_systematic)
        if sd is not None:
            out.update(vh_sd_dH=float(sd[0]), vh_sd_dS=float(sd[1]),
                       vh_sd_dG_298=float(sd[2]))
    return out

# --------------------------------------------------------------------------
# linking regions that report on the same process
# --------------------------------------------------------------------------
@dataclass
class LinkedResult:
    group: str
    regions: list                     # region names, reference first
    flipped: list                     # True where that region's A/B is swapped
    eyring: EyringResult              # pooled, in the reference region's direction
    vant_hoff: object                 # pooled ThermoResult, reference labels
    T: np.ndarray                     # every point, all regions
    region_index: np.ndarray          # which region each point came from
    k_fwd: np.ndarray                 # rate in the reference direction
    k_err: np.ndarray
    used: np.ndarray
    lnK: np.ndarray                   # signed to the reference labels
    lnK_err: np.ndarray
    measured: np.ndarray
    consistency: dict = field(default_factory=dict)
    joint: dict = None                # per-region tables from the joint fit
    pooled_eyring: EyringResult = None    # the regression the joint fit started from
    pooled_vant_hoff: object = None
    joint_error: str = ""
    eyring_linear: EyringResult = None    # ordinary least squares over every point
    eyring_reverse: EyringResult = None   # B -> A by detailed balance
    thermometry: dict = None              # temperature propagation on the pooled points


def joint_fit(fits, names, flipped, max_nfev=300, progress=None):
    """One lineshape fit over every linked region at once.

    The regions share the activation parameters (dH!, dS!) and, when their
    populations are fitted, the ground-state ones (dH0, dS0; a region whose
    labels are swapped carries them with the opposite sign).  Everything
    else -- shifts, drifts, offsets, Gaussian, baseline and one 1/T2 per
    region per spectrum -- stays the region's own.  So every spectrum of
    every region has to agree with ONE Eyring line, and a tab that cannot
    tell exchange broadening from its own linewidth (a 33 Hz pair at slow
    exchange) takes its rate from the line and lets 1/T2 absorb the width,
    instead of reporting a rate that is really a linewidth.

    1/T2 is deliberately NOT shared across regions: the field-inhomogeneity
    part of a linewidth is common to a spectrum, the natural T2 and the
    unresolved couplings are not, and different protons do not have the same
    T2.  The per-region values are returned side by side so that can be
    checked rather than assumed.

    Each region's Jacobian block only touches its own parameters and the
    shared ones, and the finite differences are grouped accordingly, so the
    joint fit costs about as much as one region's.
    """
    models = [f.model for f in fits]
    thetas = [np.asarray(f.theta_eyring, float).copy() for f in fits]
    for nm, m in zip(names, models):
        if m.mode != "eyring" or m.n_proc != 1:
            raise ValueError(f"region {nm!r}: joint fit needs a single-process "
                             "global model")
    thermo = all(f"dH_rel[1]" in m.index and m.nP == 2 for m in models)
    shared = ["dH_act", "dS_act"] + (["dH_rel[1]", "dS_rel[1]"] if thermo else [])
    for nm, m in zip(names, models):
        for sn in shared:
            if sn not in m.index:
                raise ValueError(f"region {nm!r} has no parameter {sn}")

    def sign(r, nm):
        return -1.0 if (flipped[r] and nm.startswith(("dH_rel", "dS_rel"))) else 1.0

    def shared_values(r, x):
        """The shared block as region r's own parameters.

        A swapped region's forward rate is the reference's REVERSE rate,
        k(B->A) = k(A->B) / K, so its barrier is the reference's minus the
        reaction free energy: dH! - dH0, dS! - dS0.  Tying dH!, dS! directly
        (an earlier version did) forces the two directions to have the same
        rate, which is wrong by K -- 0.1 to 0.4 kcal/mol here.  Its ground-
        state parameters simply change sign.
        """
        vals = {nm: x[s_] for s_, nm in enumerate(shared)}
        if flipped[r] and thermo:
            vals["dH_act"] = x[0] - x[2]
            vals["dS_act"] = x[1] - x[3]
            vals["dH_rel[1]"] = -x[2]
            vals["dS_rel[1]"] = -x[3]
        return vals

    own, off = [], []
    n = len(shared)
    for m in models:
        idx = [q for q, nm in enumerate(m.pnames) if nm not in shared]
        own.append(np.array(idx, dtype=int)); off.append(n); n += len(idx)

    def expand(x):
        out = []
        for r, m in enumerate(models):
            th = thetas[r].copy()
            th[own[r]] = x[off[r]:off[r] + own[r].size]
            for nm, v in shared_values(r, x).items():
                th[m.index[nm]] = v
            out.append(th)
        return out

    lb, ub = np.empty(n), np.empty(n)
    for s_, nm in enumerate(shared):
        lo, hi = -np.inf, np.inf
        for r, m in enumerate(models):
            if flipped[r] and thermo and nm.startswith(("dH_act", "dS_act")):
                continue            # its bound is on dH! - dH0, not a box
            q = m.index[nm]
            a, b = m.lb[q], m.ub[q]
            if sign(r, nm) < 0:
                a, b = -b, -a
            lo, hi = max(lo, a), min(hi, b)
        lb[s_], ub[s_] = lo, hi
    for r, m in enumerate(models):
        sl = slice(off[r], off[r] + own[r].size)
        lb[sl], ub[sl] = m.lb[own[r]], m.ub[own[r]]
    x0 = np.empty(n)
    for s_, nm in enumerate(shared):
        vals = []
        for r, m in enumerate(models):
            v = thetas[r][m.index[nm]]
            if flipped[r] and thermo:
                if nm == "dH_act":
                    v = v - thetas[r][m.index["dH_rel[1]"]]   # reverse -> forward
                elif nm == "dS_act":
                    v = v - thetas[r][m.index["dS_rel[1]"]]
                else:
                    v = -v
            vals.append(v)
        x0[s_] = float(np.clip(np.median(vals), lb[s_], ub[s_]))
    for r, m in enumerate(models):
        sl = slice(off[r], off[r] + own[r].size)
        x0[sl] = np.clip(thetas[r][own[r]], lb[sl], ub[sl])

    sizes = [int(m.residuals(thetas[r]).size) for r, m in enumerate(models)]
    n_res = int(sum(sizes))
    sparsity = np.zeros((n_res, n), dtype=bool)
    row = 0
    for r in range(len(models)):
        sparsity[row:row + sizes[r], :len(shared)] = True
        sparsity[row:row + sizes[r], off[r]:off[r] + own[r].size] = True
        row += sizes[r]

    state = {"n": 0}

    def resid(x):
        state["n"] += 1
        if progress and state["n"] % 10 == 0:
            progress(f"joint fit of {len(models)} regions "
                     f"({state['n']} evaluations)")
        return np.concatenate([m.residuals(th)
                               for m, th in zip(models, expand(x))])

    res = least_squares(resid, x0, bounds=(lb, ub), x_scale="jac",
                        jac_sparsity=sparsity, tr_solver="lsmr",
                        max_nfev=max_nfev)

    # covariance from the data rows only; each region's prior rows sit at
    # the end of its own block, so they are masked out rather than sliced
    J = res.jac
    J = J.toarray() if hasattr(J, "toarray") else np.asarray(J)
    data_rows = np.ones(n_res, dtype=bool)
    row = 0
    for r, m in enumerate(models):
        npr = m.n_prior_rows()
        if npr:
            data_rows[row + sizes[r] - npr:row + sizes[r]] = False
        row += sizes[r]
    fun = np.asarray(res.fun)[data_rows]

    class _R:                                          # what _covariance reads
        pass
    rr = _R()
    rr.jac, rr.fun, rr.x = J[data_rows], fun, res.x
    rr.cost = 0.5 * float(np.sum(fun ** 2))
    gauge_cols = []
    for r, m in enumerate(models):
        G = m.gauge_directions()
        if G is not None and np.size(G):
            G = np.asarray(G)
            if G.ndim == 1:
                G = G[:, None]
            Gj = np.zeros((n, G.shape[1]))
            Gj[off[r]:off[r] + own[r].size] = G[own[r]]
            gauge_cols.append(Gj)
    gauge = np.hstack(gauge_cols) if gauge_cols else None
    fixed = [q for q in range(n) if ub[q] - lb[q] < 1e-6]
    cov = _covariance_given(rr, int(fun.size), n, fixed, gauge=gauge)

    T_lo = min(float(m.T.min()) for m in models)
    T_hi = max(float(m.T.max()) for m in models)
    dH, dS = float(res.x[0]), float(res.x[1])
    cov_act = np.array(cov[:2, :2], dtype=float)
    dG298, e298 = _dg_stats(dH, dS, cov_act, 298.15)
    Tb = _t_min_variance(cov_act, T_lo, T_hi)
    dGb, eb = _dg_stats(dH, dS, cov_act, Tb)
    src = (f"joint lineshape fit over {len(models)} linked regions "
           "(shared dH!, dS!)")
    eyr = EyringResult(dH, dS, cov_act, dG298, e298, Tb, dGb, eb, source=src)
    vh = None
    if thermo:
        dH0, dS0 = float(res.x[2]), float(res.x[3])
        cov_th = np.array(cov[2:4, 2:4], dtype=float)
        dG0, e0 = _dg_stats(dH0, dS0, cov_th, 298.15)
        Tb0 = _t_min_variance(cov_th, T_lo, T_hi)
        dGb0, eb0 = _dg_stats(dH0, dS0, cov_th, Tb0)
        vh = ThermoResult(f"{names[0]} labels, joint", dH0, dS0, cov_th,
                          dG0, e0, Tb0, dGb0, eb0,
                          source=src.replace("dH!, dS!", "dH!, dS!, dH0, dS0"))

    # per-region tables: the rate the line gives each tab, the linewidth the
    # tab needed to fit with it, and how well it fits compared with its own
    # free fit
    ths = expand(res.x)
    tables = []
    for r, (m, f) in enumerate(zip(models, fits)):
        k_line = np.asarray(m.rates(ths[r]), float)
        r2 = np.array([m.r2(ths[r], j) for j in range(m.nT)], float)
        rms_j, rms_f = [], []
        for j in range(m.nT):
            yj, _ = m.predict(ths[r], j)
            rms_j.append(float(np.sqrt(np.mean(((m.y[j] - yj) / m.sigma[j]) ** 2))))
            yf, _ = m.predict(thetas[r], j)
            rms_f.append(float(np.sqrt(np.mean(((m.y[j] - yf) / m.sigma[j]) ** 2))))
        tables.append({"region": names[r], "flipped": bool(flipped[r]),
                       "T": [float(t) for t in m.T],
                       "tab_index": [int(i) for i in m._Tidx],
                       "k": [float(v) for v in k_line],
                       "r2": [float(v) for v in r2],
                       "rms_joint": rms_j, "rms_free": rms_f})
    return {"eyring": eyr, "vant_hoff": vh, "tables": tables,
            "n_par": int(n), "nfev": int(res.nfev), "status": int(res.status),
            "shared": shared}


def link_regions(fits, names, group="", flip=None, progress=None,
                 joint=True, eyring_weighting="ols", sigma_T_random=0.5,
                 sigma_T_systematic=1.0):
    """Pool several regions that report on ONE A <=> B process.

    Each region carries its own shifts, linewidths, offsets and baseline;
    what they share is the rate constant and the equilibrium constant.  Their
    coalescences fall at different temperatures (a 7 Hz pair merges long
    before a 41 Hz one), so between them they cover more of the Eyring line
    than any one does -- which is the lever arm that shortens the
    extrapolation to the intercept.

    Labels need not agree between regions.  Which signal a user called "A" is
    a convention, and a region whose A is the reference's B shows up as
    ln K of the opposite sign.  That is detected from the resolved tabs,
    where K is read from intensities, and corrected exactly: detailed balance
    gives k(B->A) = k(A->B) / K, so a flipped region's rate is divided by its
    own K at that temperature, and its ln K changes sign.  ``flip`` can force
    the choice per region (list of bool, or None to detect).

    The pooled Eyring and van 't Hoff regressions are weighted by each
    point's own error, so a region that is poorly determined -- or simply
    wrong -- contributes little, and its residual against the pooled line is
    reported so the disagreement is visible rather than averaged away.
    """
    n = len(fits)
    if n < 2:
        raise ValueError("linking needs at least two regions")
    T_all, ridx, kf, ke, us, lk, lke, ms = [], [], [], [], [], [], [], []
    ref_sign = None
    ref_prof = None
    flipped = []
    for r, f in enumerate(fits):
        v = (f.vant_hoff_global or f.vant_hoff_linear or [None])[0]
        nT_r = np.asarray(f.theta_independent_T, float).size
        if v is None or getattr(v, "lnK", None) is None:
            # equal populations: K = 1 by assumption, nothing to swap and
            # no van 't Hoff line; the regions share only dH!, dS!
            lnK = np.zeros(nT_r)
            lnK_err = np.full(nT_r, np.nan)
            meas = np.zeros(nT_r, dtype=bool)
        else:
            lnK = np.asarray(v.lnK, float)
            lnK_err = np.asarray(v.lnK_err, float)
            meas = np.asarray(getattr(v, "measured", None)
                              if getattr(v, "measured", None) is not None
                              else np.ones_like(lnK, bool), bool)
            # a tab killed for K in its region stays out of the group's
            # van 't Hoff line too
            vk = {round(float(t), 3)
                  for t in (f.diagnostics.get("vh_killed_temperatures_K") or [])}
            if vk:
                meas = meas & ~np.array([round(float(t), 3) in vk
                                         for t in f.theta_independent_T])
        # direction: sign of ln K where it is actually measured
        # Which way round are this region's labels?  Not from the shift
        # order -- which conformer's proton is downfield is not a chemical
        # invariant, and here B is downfield of A in two regions and upfield
        # in the third -- but from the populations: ln K read from the
        # resolved tabs' intensities.  Compare the whole ln K(T) profile
        # with the reference region's, weighted by the errors: a swapped
        # region's profile is the reference's with the sign changed, so the
        # projection is negative.  A single median would be marginal when
        # K is close to 1 at some temperatures, as it is here (K ~ 0.9).
        Tr = np.asarray(f.theta_independent_T, float)
        if flip is not None:
            fl = bool(flip[r])
        elif ref_prof is None:
            fl = False
        else:
            T0, y0, e0 = ref_prof
            common = [(i, j) for i, t in enumerate(Tr)
                      for j, t0 in enumerate(T0)
                      if abs(t - t0) < 0.05 and meas[i]
                      and np.isfinite(lnK[i]) and np.isfinite(y0[j])]
            if common:
                ii = np.array([c[0] for c in common])
                jj = np.array([c[1] for c in common])
                w = 1.0 / np.clip(lnK_err[ii] ** 2 + e0[jj] ** 2, 1e-6, None)
                fl = bool(np.sum(w * lnK[ii] * y0[jj]) < 0)
            else:
                med = float(np.median(lnK[meas])) if meas.any() else 0.0
                fl = abs(med) > 0.05 and np.sign(med) != ref_sign
        if ref_prof is None:
            ref_prof = (Tr, np.where(meas, lnK, np.nan), lnK_err)
            med = float(np.median(lnK[meas])) if meas.any() else 0.0
            ref_sign = np.sign(med) if abs(med) > 0.05 else 0.0
        flipped.append(fl)
        k = np.asarray(f.k_per_T, float)
        kerr = np.asarray(f.k_err, float)
        if fl:
            # this region's site 0 is the reference's site 1:
            #   k_ref(0->1) = k_this(1->0) = k_this(0->1) / K_this
            fac = np.exp(-lnK)
            k, kerr, lnK = k * fac, kerr * fac, -lnK
        T_all.append(np.asarray(f.theta_independent_T, float))
        ridx.append(np.full(lnK.size, r))
        kf.append(k); ke.append(kerr); us.append(np.asarray(f.used_mask, bool))
        lk.append(lnK); lke.append(lnK_err); ms.append(meas)
    T_all = np.concatenate(T_all); ridx = np.concatenate(ridx)
    kf = np.concatenate(kf); ke = np.concatenate(ke); us = np.concatenate(us)
    lk = np.concatenate(lk); lke = np.concatenate(lke); ms = np.concatenate(ms)

    ok = us & np.isfinite(kf) & (kf > 0) & np.isfinite(ke)
    if ok.sum() < 3:
        raise ValueError("linked regions leave fewer than three usable rates")
    eyr = eyring_regression(T_all[ok], kf[ok], ke[ok])
    eyr.source = f"pooled over {n} linked regions"
    okv = ms & np.isfinite(lk) & np.isfinite(lke) & (lke > 0)
    if okv.sum() < 3:
        okv = np.isfinite(lk) & np.isfinite(lke) & (lke > 0)
    vh = None
    if okv.sum() >= 3:
        vh = vant_hoff_regression(T_all[okv], lk[okv], lke[okv],
                                  pair=f"{names[0]} labels, pooled")
        vh.lnK, vh.lnK_err = lk, lke
        vh.used = okv; vh.measured = ms
        vh.source = f"pooled over {n} linked regions"

    # how far does each region sit from the pooled line, in its own sigmas?
    y = np.log(kf / T_all)
    pred = np.log(eyring_k(T_all, eyr.dH, eyr.dS) / T_all)
    cons = {}
    for r in range(n):
        m = ok & (ridx == r)
        if not m.any():
            cons[names[r]] = {"n": 0}
            continue
        z = (y[m] - pred[m]) / np.clip(ke[m] / kf[m], 1e-6, None)
        cons[names[r]] = {
            "n": int(m.sum()),
            "mean_offset_ln": float(np.mean(y[m] - pred[m])),
            "rms_sigma": float(np.sqrt(np.mean(z ** 2))),
            "flipped": bool(flipped[r]),
            "dG_298_own": float(fits[r].eyring_global.dG_298),
        }
    L = LinkedResult(group, list(names), flipped, eyr, vh, T_all, ridx,
                     kf, ke, us, lk, lke, ms, cons)
    try:
        L.thermometry = thermometry_propagation(
            T_all, kf, ok, lk if vh is not None else None,
            okv if vh is not None else None, sigma_T_random, sigma_T_systematic)
    except Exception:                                    # noqa: BLE001
        L.thermometry = None
    # the line on the group's Eyring plot: ordinary least squares over every
    # usable point of every region, in the reference direction -- the same
    # line a region's own plot shows, just with more points on it
    L.eyring_linear = eyring_regression(T_all[ok], kf[ok], ke[ok],
                                        weighting=eyring_weighting)
    L.eyring_linear.source += f", over {n} linked regions"

    def _reverse(e_, v_):
        try:
            return reverse_activation(e_, v_, float(T_all.min()),
                                      float(T_all.max()))
        except Exception:                                # noqa: BLE001
            return None
    if vh is not None:
        L.eyring_reverse = _reverse(eyr, vh)
    if not joint:
        return L
    # The pooled regressions are only a starting point and a cross-check.
    # The answer is the joint lineshape fit: every spectrum of every region
    # made to agree with one Eyring line and one van 't Hoff line.
    try:
        if progress:
            progress(f"joint fit of {n} regions")
        jf = joint_fit(fits, names, flipped, progress=progress)
    except Exception as exc:                            # noqa: BLE001
        L.joint_error = str(exc)
        return L
    L.pooled_eyring, L.pooled_vant_hoff = eyr, vh
    L.eyring = jf["eyring"]
    if jf["vant_hoff"] is not None:
        jv = jf["vant_hoff"]
        jv.lnK, jv.lnK_err = lk, lke
        jv.used, jv.measured = okv, ms
        L.vant_hoff = jv
    L.joint = {"tables": jf["tables"], "n_par": jf["n_par"],
               "nfev": jf["nfev"], "shared": jf["shared"]}
    if L.vant_hoff is not None:
        L.eyring_reverse = _reverse(L.eyring, L.vant_hoff)
    # consistency of each region's OWN tab-by-tab rates with the joint line
    pred = np.log(eyring_k(T_all, L.eyring.dH, L.eyring.dS) / T_all)
    for r in range(n):
        m = ok & (ridx == r)
        if not m.any():
            continue
        z = (y[m] - pred[m]) / np.clip(ke[m] / kf[m], 1e-6, None)
        cons[names[r]]["mean_offset_ln"] = float(np.mean(y[m] - pred[m]))
        cons[names[r]]["rms_sigma"] = float(np.sqrt(np.mean(z ** 2)))
    return L
