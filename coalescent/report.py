"""Figures and text/JSON/CSV output."""

from __future__ import annotations

import json
import os
import re

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

from .model import R_GAS, H_PLANCK, K_B, delta_g, eyring_k   # noqa: E402
from .units import DEFAULT as U_DEFAULT, get as get_units      # noqa: E402


def dg_from_k(T, k):
    """dG!(T) directly from a single rate constant (no extrapolation)."""
    return -R_GAS * T * np.log(k * H_PLANCK / (K_B * T)) / 1000.0


def _killed_mask(fit, extra=None, key="killed_temperatures_K"):
    """Tabs killed: at fit time (in the diagnostics) and, for figures written
    from the page, the ones killed there since (``extra``, temperatures)."""
    kill = {round(float(t), 3) for t in (fit.diagnostics.get(key) or [])}
    kill |= {round(float(t), 3) for t in (extra or [])}
    return np.array([round(float(t), 3) in kill
                     for t in fit.theta_independent_T])


def plot_fits(fit, outpath, title=""):
    m = fit.model
    # The model holds every tab that constrained either k or the populations,
    # so index the rates through its own original-tab index rather than
    # assuming it lines up with used_mask.
    midx = list(getattr(m, "_Tidx", np.flatnonzero(fit.used_mask)))
    k_used = fit.k_per_T[midx]
    n = m.nT
    ncol = min(4, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.0 * nrow),
                             squeeze=False)
    for i in range(nrow * ncol):
        ax = axes[i // ncol][i % ncol]
        if i >= n:
            ax.axis("off")
            continue
        yfit, _ = m.predict(fit.theta_eyring, i)
        ax.plot(m.ppm[i], m.y[i], lw=0.8, color="0.25", label="data")
        ax.plot(m.ppm[i], yfit, lw=1.1, color="crimson", label="fit")
        off = -0.18 * (m.y[i].max() - m.y[i].min())
        ax.plot(m.ppm[i], m.y[i] - yfit + off, lw=0.6, color="steelblue")
        ax.axhline(off, lw=0.4, color="0.7")
        ax.invert_xaxis()
        ax.set_yticks([])
        # 1/T2 alongside k: with r2_mode "per_temperature" it is fitted
        # freely on this tab, and both broaden the line, so the rate cannot
        # be judged without seeing the linewidth it was traded against.
        r2 = m.r2(fit.theta_eyring, i)
        tag = "" if fit.used_mask[midx[i]] else "  (k not identifiable)"
        ax.set_title(f"{m.T[i]:.1f} K   k = {k_used[i]:.3g} s$^{{-1}}${tag}\n"
                     f"1/T$_2$ = {r2:.3g} s$^{{-1}}$ "
                     f"({r2 / np.pi:.2f} Hz)", fontsize=9)
        ax.set_xlabel("ppm", fontsize=8)
        ax.tick_params(labelsize=7)
        if i == 0:
            ax.legend(fontsize=7, frameon=False)
    fig.suptitle(title or m.spec.name, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


# ---- publication figures -------------------------------------------------
# 3.3 in wide (a journal column), 600 dpi, Arial 9 pt, ticks inward, no
# title, no killed points, one line: the one chosen on the page.
PUB_RC = {"font.family": "Arial", "font.size": 9, "axes.labelsize": 9,
          "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
          "xtick.direction": "in", "ytick.direction": "in",
          "xtick.major.size": 3.5, "ytick.major.size": 3.5,
          "xtick.major.width": 0.8, "ytick.major.width": 0.8,
          "axes.linewidth": 0.8, "lines.linewidth": 1.0,
          "mathtext.fontset": "custom", "mathtext.rm": "Arial",
          "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
          "savefig.dpi": 600}
PUB_SIZE = (3.3, 2.6)


def _num(v):
    """A formatted number with a real minus sign."""
    return str(v).replace("-", "\u2212")


def _unit_tex(label):
    """Units as written in the figures: 'kcal/mol', 'cal/molK'."""
    parts = label.split("/")
    return parts[0] + "/" + "".join(parts[1:])


def _fit_mask(fit):
    """The temperatures the global lineshape fit drew its Eyring line from."""
    return np.asarray(fit.used_mask, bool) & (fit.k_per_T > 0)


def _shown_mask(fit, killed=None, shown=None):
    """The temperatures on the Eyring line as the page shows it.  ``shown``
    is the page's own list (kills, revivals and forced points made since
    the fit, all included); without it, the fit's own points minus
    ``killed``."""
    T = fit.theta_independent_T
    if shown is not None:
        s = {round(float(t), 3) for t in shown}
        m = np.array([round(float(t), 3) in s for t in T], bool)
    else:
        m = np.asarray(fit.used_mask, bool) & ~_killed_mask(fit, killed)
    return m & (fit.k_per_T > 0)


def _stale(fit, killed=None, shown=None):
    """True when the points shown are not the ones the lineshape fit was
    made with: a point killed, revived or forced on the page since.  A point
    killed BEFORE the fit is not in the fit and does not make it stale --
    after a refit the lineshape fit applies again (it used to stay on the
    regression for ever, because any killed point counted)."""
    return not np.array_equal(_shown_mask(fit, killed, shown), _fit_mask(fit))


def eyring_line(fit, line="global", killed=None, shown=None):
    """The Eyring parameters the page shows for ``line``: 'global' (the
    lineshape fit), 'ols' (unweighted regression through the rates) or
    'weighted' (weighted by the rates' formal errors).  When the points
    shown are no longer the ones the lineshape fit was made with, that fit
    is stale and the page shows the unweighted regression over the points
    shown; so does the figure."""
    if line == "global" and not _stale(fit, killed, shown):
        return fit.eyring_global
    if line == "global":
        line = "ols"
    keep = _shown_mask(fit, killed, shown)
    from .fitting import eyring_regression
    if line == "weighted":
        return eyring_regression(fit.theta_independent_T[keep],
                                 fit.k_per_T[keep], fit.k_err[keep],
                                 weighting="weighted")
    return eyring_regression(fit.theta_independent_T[keep], fit.k_per_T[keep])


def _budget_T_label(sr, ss):
    return f"temperature calibration (\u00b1{ss:g} K systematic, \u00b1{sr:g} K random)"


def _line_label(line, killed):
    if line == "global" and not killed:
        return "lineshape fit"
    return "weighted line" if line == "weighted" else "unweighted line"


def eyring_budget(fit, line="global", killed=None, sigma_T=(0.5, 1.0), r2sens=None,
                  shown=None):
    """The Eyring error budget: one (label, dH, dS, dG_298) per source, in
    kJ/mol, J/mol/K, kJ/mol.  These are the rows the page shows, computed
    the same way, so that the figures and the report quote the page's
    numbers: the fit statistics of the line in use; the scatter of the
    per-temperature rates about the floor-weighted line; the thermocouple
    errors propagated to first order; and the 1/T2 sensitivity when 1/T2
    was imposed from a reference peak."""
    from .fitting import thermometry_propagation
    res = eyring_line(fit, line, killed, shown)
    keep = _shown_mask(fit, killed, shown)
    T, k, ke = fit.theta_independent_T, fit.k_per_T, fit.k_err
    rows = [(f"fit statistics ({_line_label(line, _stale(fit, killed, shown))})",
             res.dH_err, res.dS_err, res.dG_298_err)]
    if keep.sum() >= 3:
        e = _line_errors(1.0 / T[keep], np.log(k[keep] / T[keep]),
                         np.clip(ke[keep] / k[keep], 1e-6, 10.0),
                         np.log(K_B / H_PLANCK))
        rows.append((f"scatter of the rates about the line (\u03c3_sys = {e[3]:.2f})",)
                    + e[:3])
        sr, ss = sigma_T if sigma_T else (0.0, 0.0)
        if sr > 0 or ss > 0:
            tm = thermometry_propagation(T, k, keep, None, None, sr, ss)
            if "sd_dH" in tm:
                rows.append((_budget_T_label(sr, ss),
                             tm["sd_dH"], tm["sd_dS"], tm["sd_dG_298"]))
    if r2sens and r2sens.get("dH_shift") is not None:
        pct = int(round(float(r2sens.get("frac") or 0.10) * 100))
        rows.append((f"1/T\u2082 assumption (reference peak \u00b1{pct}%)",
                     abs(float(r2sens["dH_shift"])), abs(float(r2sens["dS_shift"])),
                     abs(float(r2sens["dG_298_shift"]))))
    return rows


def combined_errors(fit, line="global", killed=None, sigma_T=(0.5, 1.0), r2sens=None,
                    shown=None):
    """The uncertainty the figures quote: the page's error budget combined
    in quadrature.  Returns (dH, dS, dG_298) in kJ/mol, J/mol/K, kJ/mol."""
    return _quad([row[1:] for row in eyring_budget(fit, line, killed, sigma_T, r2sens, shown)])


def _budget_json(rows, u):
    """The budget rows in the chosen units, with their quadrature sum."""
    if not rows:
        return None
    q = _quad([row[1:] for row in rows])

    def conv(row):
        return {"source": row[0], "dH": u.e(row[1]), "dS": u.s(row[2]),
                "dG_298": u.e(row[3])}
    return {"rows": [conv(row) for row in rows],
            "combined": conv(("combined (quadrature)",) + tuple(q))}


def budget_text(budget, u, title):
    """One error budget as the text report prints it (values already in the
    chosen units, as write_outputs stores them)."""
    if not budget:
        return ""
    rows = budget["rows"] + [budget["combined"]]
    w = max(len(row["source"]) for row in rows)
    out = [f"  {title}"]
    out.append(f"    {'source of uncertainty':<{w}}  {'\u00b1dH':>9}  {'\u00b1dS':>9}  {'\u00b1dG(298)':>9}")
    for row in rows:
        out.append(f"    {row['source']:<{w}}  {row['dH']:>9.{u.e_dp}f}  "
                   f"{row['dS']:>9.{u.s_dp}f}  {row['dG_298']:>9.{u.e_dp}f}")
    out.append(f"    ({u.energy}, {u.entropy}, {u.energy}; the combined row is what the figures quote)")
    return "\n".join(out)


def group_summary(L, payload, units=None):
    """The text report of a link group, for the terminal and summary.txt."""
    u = get_units(units or U_DEFAULT)
    out = [f"=== link group '{L.group}': {' + '.join(L.regions)} ==="]
    if L.joint:
        out.append("  joint lineshape fit: every spectrum of every region at once, one shared dH!, dS!"
                   + (", dH0, dS0" if L.vant_hoff is not None else "")
                   + f" ({L.joint.get('n_par', '?')} parameters)")
    else:
        out.append("  pooled regression of the per-region rates"
                   + (f" (joint fit failed: {L.joint_error})" if L.joint_error else ""))
    flipped = [n for n, f in zip(L.regions, L.flipped) if f]
    if flipped:
        out.append(f"  A<->B swapped to run in the direction of {L.regions[0]}: {', '.join(flipped)}")
    e = L.eyring
    out.append(f"    dH! = {u.fe(e.dH)} ± {u.ee(e.dH_err)} {u.energy}")
    out.append(f"    dS! = {u.fs(e.dS)} ± {u.se(e.dS_err)} {u.entropy}")
    out.append(f"    dG!(298.15 K) = {u.fe(e.dG_298)} ± {u.ee(e.dG_298_err)} {u.energy}")
    if L.vant_hoff is not None:
        vh = L.vant_hoff
        out.append(f"    dH0 = {u.fe(vh.dH)} ± {u.ee(vh.dH_err)} {u.energy}   "
                   f"dS0 = {u.fs(vh.dS)} ± {u.se(vh.dS_err)} {u.entropy}   "
                   f"dG0(298.15 K) = {u.fe(vh.dG_298)} ± {u.ee(vh.dG_298_err)} {u.energy}")
    for name, cst in (L.consistency or {}).items():
        own = cst.get("dG_298_own")
        out.append(f"    {name}: {cst.get('n', '?')} points, "
                   f"rms deviation from the group line {cst.get('rms_sigma', float('nan')):.1f} sigma"
                   + (f", own dG!(298) {u.fe(own)} {u.energy}" if own is not None else ""))
    out.append("")
    out.append(budgets_text(payload, u))
    return "\n".join(out)


def budgets_text(payload, u):
    """The Eyring and, when there is one, the van 't Hoff budget of a
    results payload, for summary.txt."""
    u = get_units(u or U_DEFAULT)
    eb = payload.get("error_budget") or {}
    parts = [budget_text(eb.get("eyring"), u, "ERROR BUDGET  dH!, dS!, dG!(298)")]
    if eb.get("vant_hoff"):
        parts.append(budget_text(eb["vant_hoff"], u, "ERROR BUDGET  dH0, dS0, dG0(298)"))
    return "\n\n".join(p for p in parts if p)


def _pm(fmt_fn, err):
    """An error formatted like its value, never shown as zero: at least one
    unit in the last decimal."""
    txt = fmt_fn(err)
    if float(txt.replace("\u2212", "-")) == 0.0:
        dec = len(txt.split(".")[1]) if "." in txt else 0
        txt = fmt_fn(10.0 ** (-dec) if dec else 1.0)
    return txt


# ---- publication figures: shared machinery --------------------------------
def _decimals(err, dec):
    """How many decimals to show a value and its error with: the unit's
    default, one fewer for every power of ten the error reaches (4.78 +-
    1.24 is written 4.8 +- 1.2), never more than the default."""
    if not (err > 0) or not np.isfinite(err):
        return dec
    return int(max(0, min(dec, dec - int(np.floor(np.log10(err))) - 1)))


def _pair(val, err, dec):
    """'value (± error)' with a real minus sign; the error never reads as
    zero (at least one unit of the last decimal shown)."""
    d = _decimals(err, dec)
    e = err if err > 0 and np.isfinite(err) else 0.0
    if round(e, d) == 0:
        e = 10.0 ** (-d)
    v = f"{val:.{d}f}".replace("-", "−")
    return f"{v} (± {e:.{d}f})"


def _e_pair(u, v_kj, e_kj):
    return _pair(u.e(v_kj), u.e(e_kj), u.e_dp)


def _s_pair(u, v_j, e_j):
    return _pair(u.s(v_j), u.s(e_j), u.s_dp)


def _floor_line(x, y, err):
    """Straight line y = a + b x with sigma_i^2 = err_i^2 + s_sys^2, s_sys
    grown until the reduced chi^2 is 1 (zero if the errors already explain
    the scatter).  Returns (a, b, var_a, var_b, cov_ab, s_sys)."""
    x, y, err = (np.asarray(v, float) for v in (x, y, err))
    n = x.size
    if n < 3:
        return None

    def solve(ss):
        W = 1.0 / (err ** 2 + ss * ss)
        S, Sx, Sy = W.sum(), (W * x).sum(), (W * y).sum()
        Sxx, Sxy = (W * x * x).sum(), (W * x * y).sum()
        D = S * Sxx - Sx * Sx
        if not np.isfinite(D) or D == 0:
            return None
        b = (S * Sxy - Sx * Sy) / D
        a = (Sxx * Sy - Sx * Sxy) / D
        chi = float((W * (y - a - b * x) ** 2).sum())
        return a, b, chi, S, Sx, Sxx, D
    f0 = solve(0.0)
    if f0 is None:
        return None
    ss = 0.0
    if f0[2] / (n - 2) > 1.0:
        lo, hi = 0.0, 10.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            f = solve(mid)
            if f is not None and f[2] / (n - 2) > 1.0:
                lo = mid
            else:
                hi = mid
        ss = hi
    a, b, chi, S, Sx, Sxx, D = solve(ss)
    s2 = 1.0 if ss > 0 else max(chi / (n - 2), 1e-12)
    return a, b, s2 * Sxx / D, s2 * S / D, -s2 * Sx / D, ss


def _line_errors(x, y, err, shift):
    """dH, dS and dG(298) errors (kJ/mol, J/mol/K, kJ/mol) of the floor-
    weighted line y = a + b/T:  dH = -R b / 1000,  dS = R (a - shift);
    the fourth element is the floor s_sys itself."""
    f = _floor_line(x, y, err)
    if f is None:
        return (0.0, 0.0, 0.0, 0.0)
    a, b, va, vb, cab, _ = f
    cHH = (R_GAS / 1000.0) ** 2 * vb
    cSS = R_GAS ** 2 * va
    cHS = -(R_GAS ** 2 / 1000.0) * cab
    g = np.array([1.0, -298.15 / 1000.0])
    vG = g[0] ** 2 * cHH + 2 * g[0] * g[1] * cHS + g[1] ** 2 * cSS
    return (float(np.sqrt(cHH)), float(np.sqrt(cSS)), float(np.sqrt(max(vG, 0.0))),
            float(f[5]))


def _quad(rows):
    a = np.array([r for r in rows if r is not None], dtype=float)
    return tuple(float(v) for v in np.sqrt(np.nansum(a ** 2, axis=0)))


def _pub_axes():
    fig, ax = plt.subplots(figsize=PUB_SIZE)
    return fig, ax


def _style(i):
    """Marker style of the i-th series in a group figure: open black
    markers, one shape per region, so that overlapping points stay
    visible."""
    return dict(fmt=MARKERS[i % len(MARKERS)], color="0.15", mfc="white", ms=3.0,
                capsize=1.5, elinewidth=0.7)


_LOCS = ["upper right", "upper left", "lower right", "lower left",
         "center right", "center left", "upper center", "lower center"]


def _bbox_cost(bb, pts, line_pts, occupied):
    """How badly a legend box (display coords) sits: data points inside it
    count most, samples of the line next, overlap with another legend after
    that, so a legend goes to the emptiest corner and never on the data."""
    pad = 8.0   # px: a marker and its error-bar caps around each centre

    def inside(P):
        return int(((P[:, 0] >= bb.x0 - pad) & (P[:, 0] <= bb.x1 + pad)
                    & (P[:, 1] >= bb.y0 - pad) & (P[:, 1] <= bb.y1 + pad)).sum())
    cost = 1000.0 * inside(pts) + 1.0 * inside(line_pts)
    for ob in occupied:
        ix = max(0.0, min(bb.x1, ob.x1) - max(bb.x0, ob.x0))
        iy = max(0.0, min(bb.y1, ob.y1) - max(bb.y0, ob.y0))
        cost += 1e4 * (ix * iy > 0)
    return cost


def _finish(fig, ax, outpath, xs, ys, line_xy=None, params=None, series=None):
    """Lay the figure out and place the legends where they cover no data:
    ``params`` (the line's parameters, regular 9 pt) and ``series`` (the
    regions or sites, 7 pt, tight) are (handles, labels) pairs.  Every
    standard location is tried for each; when none is free of data the
    frame is extended, upward first and then downward, to make room."""
    fig.tight_layout(pad=0.4)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    xs = np.asarray(xs, float).ravel()
    ys = np.asarray(ys, float).ravel()

    def display():
        pts = ax.transData.transform(np.column_stack([xs, ys]))
        lp = (ax.transData.transform(np.column_stack(line_xy))
              if line_xy is not None else np.zeros((0, 2)))
        return pts, lp

    def trial(hs, ls, kw, locs, occupied):
        pts, lp = display()
        best = None
        for loc in locs:
            leg = ax.legend(hs, ls, loc=loc, frameon=False, **kw)
            bb = leg.get_window_extent(ren)
            c = _bbox_cost(bb, pts, lp, occupied)
            if best is None or c < best[0]:
                best = (c, loc, bb)
            leg.remove()
        return best

    def extend(top, height_px):
        y0, y1 = ax.get_ylim()
        frac = height_px / ax.get_window_extent(ren).height + 0.06
        room = frac * (y1 - y0) / max(1.0 - frac, 0.3)
        ax.set_ylim(y0, y1 + room) if top else ax.set_ylim(y0 - room, y1)
        fig.canvas.draw()

    specs = []
    if params and params[0]:
        specs.append((params, dict(fontsize=9, handlelength=1.2)))
    if series and series[0]:
        specs.append((series, dict(fontsize=7, handlelength=1.0, labelspacing=0.15,
                                   handletextpad=0.4, borderpad=0.2, borderaxespad=0.4)))
    occupied = []
    for (hs, ls), kw in specs:
        best = trial(hs, ls, kw, _LOCS, occupied)
        if best[0] >= 1000.0:
            extend(True, best[2].height)
            best = trial(hs, ls, kw, ("upper right", "upper left", "upper center"), occupied)
        if best[0] >= 1000.0:
            extend(False, best[2].height)
            best = trial(hs, ls, kw, ("lower right", "lower left", "lower center"), occupied)
        leg = ax.legend(hs, ls, loc=best[1], frameon=False, **kw)
        ax.add_artist(leg)
        occupied.append(best[2])
    fig.savefig(outpath)
    plt.close(fig)


def _frame(ax, xs, ys_list):
    """Axes limits with a 6% margin from the data, set before the line is
    drawn so that it runs from frame edge to frame edge."""
    xs = np.asarray(xs, float)
    xlim = (xs.min() - 0.06 * np.ptp(xs), xs.max() + 0.06 * np.ptp(xs))
    ax.set_xlim(*xlim)
    span = np.concatenate([np.asarray(v, float).ravel() for v in ys_list])
    ax.set_ylim(span.min() - 0.06 * np.ptp(span), span.max() + 0.06 * np.ptp(span))
    return xlim


MARKERS = ["o", "s", "^", "D", "v", "P"]


def _series(ax, x, y, yerr, region_idx, region_names):
    """Draw one error-bar series per region and return the legend handles
    and labels (none for a single region)."""
    hs, ls = [], []
    multi = region_names is not None and len(region_names) > 1
    for r in sorted(set(region_idx)):
        m = region_idx == r
        st = _style(r) if multi else dict(fmt="o", color="0.15", ms=3.5,
                                          capsize=2, elinewidth=0.8)
        h = ax.errorbar(x[m], y[m], yerr=yerr[m], markeredgewidth=0.6 if multi else 0.8,
                        zorder=2, **st)
        if multi:
            hs.append(h)
            ls.append(region_names[r])
    return hs, ls


def _eyring_fig(u, T, k, ke, region_idx, region_names, res, errs, outpath):
    """One Eyring figure: points (black, one marker per region), the chosen
    line in red, legend = the parameters with their combined errors."""
    x, y, yerr = 1000.0 / T, np.log(k / T), np.clip(ke / k, 0, 3)
    with plt.rc_context(PUB_RC):
        fig, ax = _pub_axes()
        xlim = _frame(ax, x, [y - yerr, y + yerr])
        xx = np.linspace(*xlim, 200)
        yl = np.log(eyring_k(1000.0 / xx, res.dH, res.dS) * xx / 1000.0)
        _frame(ax, x, [y - yerr, y + yerr, yl])
        (ln,) = ax.plot(xx, yl, "-", color="crimson", zorder=1,
                        label=(f"$\\Delta H^\\ddag$ = {_e_pair(u, res.dH, errs[0])} "
                               f"{_unit_tex(u.energy)}\n"
                               f"$\\Delta S^\\ddag$ = {_s_pair(u, res.dS, errs[1])} "
                               f"{_unit_tex(u.entropy)}"))
        hs, ls = _series(ax, x, y, yerr, region_idx, region_names)
        ax.set_xlabel("1000 / $T$ (K$^{-1}$)")
        ax.set_ylabel("ln($k$ / $T$)")
        _finish(fig, ax, outpath, np.concatenate([x, x]), np.concatenate([y - yerr, y + yerr]),
                (xx, yl), ([ln], [ln.get_label()]), (hs, ls))


def _free_energy_fig(u, T, k, ke, region_idx, region_names, res, eG, outpath):
    dg = u.e(dg_from_k(T, k))
    dg_e = u.e(np.abs(R_GAS * T * (ke / k) / 1000.0))
    with plt.rc_context(PUB_RC):
        fig, ax = _pub_axes()
        xlim = _frame(ax, T, [dg - dg_e, dg + dg_e])
        TT = np.linspace(*xlim, 200)
        yl = u.e(delta_g(TT, res.dH, res.dS))
        _frame(ax, T, [dg - dg_e, dg + dg_e, yl])
        (ln,) = ax.plot(TT, yl, "-", color="crimson", zorder=1,
                        label=(f"$\\Delta G^\\ddag$(298.15 K) = {_e_pair(u, res.dG_298, eG)} "
                               f"{_unit_tex(u.energy)}"))
        hs, ls = _series(ax, T, dg, dg_e, region_idx, region_names)
        ax.set_xlabel("$T$ (K)")
        ax.set_ylabel(f"$\\Delta G^\\ddag$ ({_unit_tex(u.energy)})")
        _finish(fig, ax, outpath, np.concatenate([T, T]), np.concatenate([dg - dg_e, dg + dg_e]),
                (TT, yl), ([ln], [ln.get_label()]), (hs, ls))


def _vant_hoff_fig(u, T, lnK, lnK_err, region_idx, region_names, res, errs, outpath):
    x, e = 1000.0 / T, np.clip(lnK_err, 0, 3)
    with plt.rc_context(PUB_RC):
        fig, ax = _pub_axes()
        xlim = _frame(ax, x, [lnK - e, lnK + e])
        xx = np.linspace(*xlim, 200)
        yl = (res.dS - 1000.0 * res.dH / (1000.0 / xx)) / R_GAS
        _frame(ax, x, [lnK - e, lnK + e, yl])
        (ln,) = ax.plot(xx, yl, "-", color="steelblue", zorder=1,
                        label=(f"$\\Delta H^\\circ$ = {_e_pair(u, res.dH, errs[0])} "
                               f"{_unit_tex(u.energy)}\n"
                               f"$\\Delta S^\\circ$ = {_s_pair(u, res.dS, errs[1])} "
                               f"{_unit_tex(u.entropy)}"))
        hs, ls = _series(ax, x, lnK, e, region_idx, region_names)
        ax.set_xlabel("1000 / $T$ (K$^{-1}$)")
        ax.set_ylabel("ln $K$")
        _finish(fig, ax, outpath, np.concatenate([x, x]), np.concatenate([lnK - e, lnK + e]),
                (xx, yl), ([ln], [ln.get_label()]), (hs, ls))


def _populations_fig(u, T, lnK, labels, res, outpath):
    """Site populations from the measured K at each temperature (points)
    and from the van 't Hoff law (lines)."""
    K = np.exp(lnK)
    pB = K / (1.0 + K)
    pA = 1.0 - pB
    with plt.rc_context(PUB_RC):
        fig, ax = _pub_axes()
        xlim = _frame(ax, T, [pA, pB])
        TT = np.linspace(*xlim, 200)
        KK = np.exp((res.dS - 1000.0 * res.dH / TT) / R_GAS)
        lB = KK / (1.0 + KK)
        _frame(ax, T, [pA, pB, lB, 1.0 - lB])
        ax.plot(TT, 1.0 - lB, "-", color="steelblue", zorder=1)
        ax.plot(TT, lB, "-", color="steelblue", zorder=1)
        (ha,) = ax.plot(T, pA, "o", ms=3.5, color="0.15", zorder=2, label=labels[0])
        (hb,) = ax.plot(T, pB, "o", ms=3.5, mfc="white", mec="0.15", markeredgewidth=0.8,
                        zorder=2, label=labels[1])
        ax.set_xlabel("$T$ (K)")
        ax.set_ylabel("population")
        _finish(fig, ax, outpath, np.concatenate([T, T]), np.concatenate([pA, pB]),
                (np.concatenate([TT, TT]), np.concatenate([1.0 - lB, lB])),
                None, ([ha, hb], [labels[0], labels[1]]))


# ---- what each figure draws: a region --------------------------------------
def _region_points(fit, killed, shown=None):
    T, k, ke = fit.theta_independent_T, fit.k_per_T, fit.k_err
    alive = _shown_mask(fit, killed, shown)
    return T[alive], k[alive], ke[alive]


def _vh_masks(fit, killed_vh=None, shown_vh=None):
    """(v, fitted, shown) for the van 't Hoff points: the fitted result, the
    temperatures it was made with, and the ones the page shows (its own
    list ``shown_vh``, or the fitted ones minus ``killed_vh``)."""
    v = (fit.vant_hoff_global or fit.vant_hoff_linear or [None])[0]
    if v is None or getattr(v, "lnK", None) is None:
        return None, None, None
    lnK = np.asarray(v.lnK, float)
    used = getattr(v, "used", None)
    used = np.asarray(used, bool) if used is not None else np.ones_like(lnK, bool)
    fitted = used & np.isfinite(lnK)
    if shown_vh is not None:
        s = {round(float(t), 3) for t in shown_vh}
        shown = np.array([round(float(t), 3) in s for t in fit.theta_independent_T],
                         bool) & np.isfinite(lnK)
    else:
        shown = fitted & ~_killed_mask(fit, killed_vh, key="vh_killed_temperatures_K")
    return v, fitted, shown


def _vh_stale(fit, killed_vh=None, shown_vh=None):
    v, fitted, shown = _vh_masks(fit, killed_vh, shown_vh)
    return v is not None and not np.array_equal(fitted, shown) and int(shown.sum()) >= 3


def _region_vh(fit, killed_vh, shown_vh=None):
    v, fitted, shown = _vh_masks(fit, killed_vh, shown_vh)
    if v is None:
        return None, None, None, None
    T = fit.theta_independent_T
    return v, T[shown], np.asarray(v.lnK, float)[shown], np.asarray(v.lnK_err, float)[shown]


def vant_hoff_line(fit, killed_vh=None, shown_vh=None):
    """The van 't Hoff line the page shows: the fitted one, or -- once the
    points shown are no longer the ones it was fitted with -- the regression
    over the points shown."""
    from .fitting import vant_hoff_regression
    v, T, lnK, err = _region_vh(fit, killed_vh, shown_vh)
    if v is None:
        return None
    if not _vh_stale(fit, killed_vh, shown_vh):
        return v
    return vant_hoff_regression(T, lnK)


def plot_eyring(fit, outpath, title="", units=None, line="global", killed=None,
                sigma_T=(0.5, 1.0), r2sens=None, shown=None):
    u = get_units(units or U_DEFAULT)
    T, k, ke = _region_points(fit, killed, shown)
    res = eyring_line(fit, line, killed, shown)
    errs = combined_errors(fit, line, killed, sigma_T, r2sens, shown)
    _eyring_fig(u, T, k, ke, np.zeros(T.size, int), None, res, errs, outpath)


def plot_free_energy(fit, outpath, units=None, line="global", killed=None,
                     sigma_T=(0.5, 1.0), r2sens=None, shown=None):
    u = get_units(units or U_DEFAULT)
    T, k, ke = _region_points(fit, killed, shown)
    res = eyring_line(fit, line, killed, shown)
    errs = combined_errors(fit, line, killed, sigma_T, r2sens, shown)
    _free_energy_fig(u, T, k, ke, np.zeros(T.size, int), None, res, errs[2], outpath)


def vh_budget(fit, killed_vh=None, sigma_T=(0.5, 1.0), shown_vh=None):
    """The van 't Hoff error budget (kJ/mol, J/mol/K, kJ/mol), the rows the
    page shows: fit statistics of the line in use, the scatter of ln K
    about the floor-weighted line, the temperature calibration."""
    from .fitting import thermometry_propagation
    res = vant_hoff_line(fit, killed_vh, shown_vh)
    _, T, lnK, err = _region_vh(fit, killed_vh, shown_vh)
    if res is None:
        return []
    fitted = not _vh_stale(fit, killed_vh, shown_vh)
    rows = [(f"fit statistics ({'lineshape fit' if fitted else 'unweighted line'})",
             res.dH_err, res.dS_err, res.dG_298_err)]
    if T.size >= 3:
        e = _line_errors(1.0 / T, lnK, np.clip(err, 1e-6, 10.0), 0.0)
        rows.append((f"scatter of ln K about the line (\u03c3_sys = {e[3]:.3f})",) + e[:3])
        sr, ss = sigma_T if sigma_T else (0.0, 0.0)
        if sr > 0 or ss > 0:
            tm = thermometry_propagation(T, np.ones_like(T), np.zeros(T.size, bool), lnK,
                                         np.ones(T.size, bool), sr, ss)
            if "vh_sd_dH" in tm:
                rows.append((_budget_T_label(sr, ss),
                             tm["vh_sd_dH"], tm["vh_sd_dS"], tm["vh_sd_dG_298"]))
    return rows


def vh_combined_errors(fit, killed_vh=None, sigma_T=(0.5, 1.0), shown_vh=None):
    """The van 't Hoff error budget in quadrature."""
    rows = vh_budget(fit, killed_vh, sigma_T, shown_vh)
    return _quad([row[1:] for row in rows]) if rows else (0.0, 0.0, 0.0)


def plot_vant_hoff(fit, outpath, title="", units=None, killed_vh=None,
                   sigma_T=(0.5, 1.0), shown_vh=None):
    u = get_units(units or U_DEFAULT)
    v, T, lnK, err = _region_vh(fit, killed_vh, shown_vh)
    if v is None or T.size < 2:
        return False
    res = vant_hoff_line(fit, killed_vh, shown_vh)
    errs = vh_combined_errors(fit, killed_vh, sigma_T, shown_vh)
    _vant_hoff_fig(u, T, lnK, err, np.zeros(T.size, int), None, res, errs, outpath)
    return True


def plot_populations(fit, outpath, units=None, killed_vh=None, shown_vh=None):
    u = get_units(units or U_DEFAULT)
    v, T, lnK, err = _region_vh(fit, killed_vh, shown_vh)
    if v is None or T.size < 2:
        return False
    res = vant_hoff_line(fit, killed_vh, shown_vh)
    labels = list(getattr(fit.model, "species_labels",
                          [s.label for s in fit.model.spec.sites]))[:2]
    _populations_fig(u, T, lnK, labels, res, outpath)
    return True


# ---- what each figure draws: a link group ----------------------------------
def _group_points(L, kills, which="k"):
    """The pooled points with the page's kills applied.  ``kills`` maps a
    region name to (killed temperatures, killed-for-K temperatures)."""
    T = np.asarray(L.T, float)
    ridx = np.asarray(L.region_index, int)
    dead = np.zeros(T.size, bool)
    for i in range(T.size):
        kd, kv = kills.get(L.regions[ridx[i]], ([], []))
        lst = kv if which == "K" else kd
        dead[i] = any(abs(float(t) - T[i]) < 0.05 for t in lst)
    return dead


def _group_masks(L, kills=None, shown=None):
    """The Eyring points of a link group: (fitted, shown).  ``shown`` maps a
    region to {"ey": [...], "vh": [...]}, the page's own lists; without it,
    the group's own points minus the page's kills."""
    T = np.asarray(L.T, float)
    k = np.asarray(L.k_fwd, float)
    ridx = np.asarray(L.region_index, int)
    fitted = np.asarray(L.used, bool) & (k > 0)
    if shown:
        m = np.zeros(T.size, bool)
        for i in range(T.size):
            lst = (shown.get(L.regions[ridx[i]]) or {}).get("ey")
            m[i] = fitted[i] if lst is None else any(abs(float(t) - T[i]) < 0.05 for t in lst)
        show = m & (k > 0)
    else:
        show = fitted & ~_group_points(L, kills or {}, "k")
    return fitted, show


def group_eyring_line(L, line, show, stale):
    from .fitting import eyring_regression
    if line == "global" and not stale:
        return L.eyring
    T, k, ke = np.asarray(L.T)[show], np.asarray(L.k_fwd)[show], np.asarray(L.k_err)[show]
    if line == "weighted":
        return eyring_regression(T, k, ke, weighting="weighted")
    return eyring_regression(T, k)


def group_budget(L, line, show, stale, fits_by_name, sigma_T):
    """The Eyring error budget of a link group, the rows the page shows for
    the group: fit statistics of the line in use, scatter of the pooled
    rates about the floor-weighted line, temperature calibration, and the
    disagreement between the regions' own values."""
    from .fitting import thermometry_propagation
    res = group_eyring_line(L, line, show, stale)
    keep = show
    T, k, ke = np.asarray(L.T, float), np.asarray(L.k_fwd, float), np.asarray(L.k_err, float)
    rows = [(f"fit statistics ({_line_label(line, stale)})",
             res.dH_err, res.dS_err, res.dG_298_err)]
    if keep.sum() >= 3:
        e = _line_errors(1.0 / T[keep], np.log(k[keep] / T[keep]),
                         np.clip(ke[keep] / k[keep], 1e-6, 10.0),
                         np.log(K_B / H_PLANCK))
        rows.append((f"scatter of the rates about the line (\u03c3_sys = {e[3]:.2f})",)
                    + e[:3])
        sr, ss = sigma_T if sigma_T else (0.0, 0.0)
        if sr > 0 or ss > 0:
            tm = thermometry_propagation(T, k, keep, None, None, sr, ss)
            if "sd_dH" in tm:
                rows.append((_budget_T_label(sr, ss),
                             tm["sd_dH"], tm["sd_dS"], tm["sd_dG_298"]))
    own = [fits_by_name[n].eyring_global for n in L.regions if n in fits_by_name]
    if len(own) >= 2:
        rows.append((f"disagreement between the {len(own)} regions (sd of their own values)",)
                    + tuple(float(np.std([getattr(o, a) for o in own], ddof=1))
                            for a in ("dH", "dS", "dG_298")))
    return rows


def group_combined_errors(L, line, show, stale, fits_by_name, sigma_T):
    return _quad([row[1:] for row in group_budget(L, line, show, stale, fits_by_name, sigma_T)])


def group_vh_budget(L, deadv, fits_by_name, sigma_T):
    """The van 't Hoff line of a link group, its error budget rows and the
    mask of the pooled points it runs through; (None, [], mask) with fewer
    than three points carrying a K."""
    from .fitting import vant_hoff_regression, thermometry_propagation
    T = np.asarray(L.T, float)
    lnK, lke = np.asarray(L.lnK, float), np.asarray(L.lnK_err, float)
    alv = np.asarray(L.measured, bool) & np.isfinite(lnK) & ~deadv
    if L.vant_hoff is None or alv.sum() < 3:
        return None, [], alv
    fitted = np.asarray(L.measured, bool) & np.isfinite(lnK)
    fresh = bool(np.array_equal(alv, fitted))
    vres = L.vant_hoff if fresh else vant_hoff_regression(T[alv], lnK[alv])
    rows = [(f"fit statistics ({'lineshape fit' if fresh else 'unweighted line'})",
             vres.dH_err, vres.dS_err, vres.dG_298_err)]
    e = _line_errors(1.0 / T[alv], lnK[alv], np.clip(lke[alv], 1e-6, 10.0), 0.0)
    rows.append((f"scatter of ln K about the line (\u03c3_sys = {e[3]:.3f})",) + e[:3])
    sr, ss = sigma_T if sigma_T else (0.0, 0.0)
    if sr > 0 or ss > 0:
        n = int(alv.sum())
        tm = thermometry_propagation(T[alv], np.ones(n), np.zeros(n, bool),
                                     lnK[alv], np.ones(n, bool), sr, ss)
        if "vh_sd_dH" in tm:
            rows.append((_budget_T_label(sr, ss),
                         tm["vh_sd_dH"], tm["vh_sd_dS"], tm["vh_sd_dG_298"]))
    own = [(fits_by_name[n].vant_hoff_global or [None])[0] for n in L.regions
           if n in fits_by_name]
    own = [o for o in own if o is not None]
    if len(own) >= 2:
        rows.append((f"disagreement between the {len(own)} regions (sd of their own values)",)
                    + tuple(float(np.std([getattr(o, a) for o in own], ddof=1))
                            for a in ("dH", "dS", "dG_298")))
    return vres, rows, alv


def write_group_outputs(L, fits_by_name, outdir, units=None, line="global",
                        kills=None, sigma_T=(0.5, 1.0), shown=None):
    """The publication figures for a link group: every region's points,
    one line, the same format as a region's figures; and a results JSON
    with the values and the error budgets the figures quote."""
    u = get_units(units or U_DEFAULT)
    kills = kills or {}
    name = "group_" + str(L.group).replace("/", "-").replace(" ", "_")
    T, k, ke = np.asarray(L.T, float), np.asarray(L.k_fwd, float), np.asarray(L.k_err, float)
    ridx = np.asarray(L.region_index, int)
    fitted, alive = _group_masks(L, kills, shown)
    stale = not np.array_equal(fitted, alive)
    res = group_eyring_line(L, line, alive, stale)
    rows = group_budget(L, line, alive, stale, fits_by_name, sigma_T)
    errs = _quad([row[1:] for row in rows])
    _eyring_fig(u, T[alive], k[alive], ke[alive], ridx[alive], list(L.regions),
                res, errs, os.path.join(outdir, f"{name}_eyring.png"))
    _free_energy_fig(u, T[alive], k[alive], ke[alive], ridx[alive], list(L.regions),
                     res, errs[2], os.path.join(outdir, f"{name}_free_energy.png"))

    def vals(x):
        return {"dH": u.e(x.dH), "dH_err": u.e(x.dH_err), "dS": u.s(x.dS),
                "dS_err": u.s(x.dS_err), "dG_298": u.e(x.dG_298),
                "dG_298_err": u.e(x.dG_298_err)}
    payload = {"group": str(L.group), "regions": list(L.regions),
               "units": {"energy": u.energy, "entropy": u.entropy, "name": u.name},
               "eyring": vals(res), "vant_hoff": None,
               "error_budget": {"eyring": _budget_json(rows, u), "vant_hoff": None}}
    if L.vant_hoff is not None:
        lnK, lke = np.asarray(L.lnK, float), np.asarray(L.lnK_err, float)
        deadv = _group_points(L, kills, "K")
        vres, vrows, alv = group_vh_budget(L, deadv, fits_by_name, sigma_T)
        if vres is not None:
            _vant_hoff_fig(u, T[alv], lnK[alv], lke[alv], ridx[alv], list(L.regions),
                           vres, _quad([row[1:] for row in vrows]),
                           os.path.join(outdir, f"{name}_vanthoff.png"))
            payload["vant_hoff"] = vals(vres)
            payload["error_budget"]["vant_hoff"] = _budget_json(vrows, u)
    from .session import json_write
    with open(os.path.join(outdir, f"{name}_results.json"), "w") as fh:
        json_write(payload, fh, indent=2)
    return payload


def _t_label(T, dec=None, unit="K"):
    """A temperature for a figure label.  With ``dec`` decimals it is rounded
    half up on the decimal digits (298.15 -> 298.2), not on the binary
    value, which sits just below 298.15 and would round down; without,
    it is written as entered (298.15, 275.5, 298).  ``T`` is in kelvin; with
    ``unit`` "C" the label is in degrees Celsius (298.15 -> 25, 248 ->
    -25.15), a temperature below zero with a true minus sign."""
    from decimal import Decimal, ROUND_HALF_UP
    if unit != "C":
        if dec is None:
            return f"{round(float(T), 2):g}"
        q = Decimal(1).scaleb(-int(dec))
        return str(Decimal(repr(round(float(T), 6))).quantize(q, rounding=ROUND_HALF_UP))
    # the subtraction is done on the decimal digits too: 298.15 - 273.15 is
    # 25, not 24.999999999999977
    c = Decimal(repr(round(float(T), 6))) - Decimal("273.15")
    if dec is None:
        text = f"{float(round(c, 2)):g}"
    else:
        text = str(c.quantize(Decimal(1).scaleb(-int(dec)), rounding=ROUND_HALF_UP))
    if float(text) == 0:
        text = text.lstrip("-")                      # no "-0"
    return text.replace("-", "\u2212")


def _fit_trace(fit, T):
    """(ppm, data, fit) of the spectrum at T for this region, from the model
    that fitted it, or None when the region has no such spectrum."""
    Tall = np.asarray(fit.theta_independent_T, float)
    i = int(np.argmin(np.abs(Tall - float(T))))
    if abs(float(Tall[i]) - float(T)) > 0.3:
        return None
    m = fit.model
    midx = list(getattr(m, "_Tidx", np.flatnonzero(fit.used_mask)))
    if i in midx:
        j = midx.index(i)
        yfit, _ = m.predict(fit.theta_eyring, j)
        return np.asarray(m.ppm[j]), np.asarray(m.y[j]), np.asarray(yfit)
    mi, thi, ji = fit.tab(i)          # a killed spectrum has a fit of its own
    yfit, _ = mi.predict(thi, ji)
    return np.asarray(mi.ppm[ji]), np.asarray(mi.y[ji]), np.asarray(yfit)


# ---- the stack figure of step 4 --------------------------------------------
# Two options beside the columns: the size of the text and the file types the
# figure is written in.  Both are optional; without them the figure is what
# it always was, Arial 9 pt in one PNG file.
FIGURE_FORMATS = ("png", "jpg", "jpeg", "tif", "tiff", "pdf", "svg", "eps", "ps", "webp")
FIGURE_FONT = 9.0
FIGURE_FONT_RANGE = (4.0, 24.0)
FIGURE_LINES = (1.0, 0.4, "crimson")  # the spectrum and the fit drawn over it, in points; the colour of the fit
FIGURE_LINE_RANGE = (0.1, 5.0)
FIGURE_UNIT = "K"                     # temperatures are written in kelvin
FIGURE_WIDTH = 3.3                    # inches: one journal column
FIGURE_WIDTH_RANGE = (1.0, 20.0)      # inches
FIGURE_MAX_TICKS = 60
_SAVE_KW = {"jpg": {"pil_kwargs": {"quality": 95}}, "jpeg": {"pil_kwargs": {"quality": 95}},
            "tif": {"pil_kwargs": {"compression": "tiff_lzw"}},
            "tiff": {"pil_kwargs": {"compression": "tiff_lzw"}}}


def figure_options(name=None, font=None, formats=None):
    """The options of the stack figure, checked: ``(stem, font, formats)``.

    ``name`` is the file name asked for; an extension that is one of
    FIGURE_FORMATS is taken off it and, when no format is asked for, is the
    format (so ``figure_stack.png`` and ``figure_stack`` both give a PNG, as
    before).  ``font`` is the size of the text in points (9 when None).
    ``formats`` is a list, or a string with commas or spaces, of the file
    types to write (PNG when None or empty); a format named twice is written
    once.  A ValueError carries a message for the user."""
    name = os.path.basename(str(name or "").strip()) or "figure_stack.png"
    stem, ext = os.path.splitext(name)
    ext = ext[1:].lower()
    if ext not in FIGURE_FORMATS or not stem:
        stem, ext = name, ""
    if isinstance(formats, str):
        formats = re.split(r"[,;\s]+", formats)
    out = []
    for f in formats or []:
        f = str(f).strip().lower().lstrip(".")
        if not f:
            continue
        if f not in FIGURE_FORMATS:
            raise ValueError(f'format: "{f}" is not a file type the figure can be written in '
                             f"(use {', '.join(FIGURE_FORMATS)})")
        if f not in out:
            out.append(f)
    if not out:
        out = [ext or "png"]
    lo, hi = FIGURE_FONT_RANGE
    if font is None or (isinstance(font, str) and not font.strip()):
        size = FIGURE_FONT
    else:
        try:
            size = float(font)
        except (TypeError, ValueError):
            size = float("nan")
        if not (lo <= size <= hi):                      # false for nan as well
            raise ValueError(f"font: the size of the text in points, from {lo:g} to {hi:g}")
    return stem, size, out


def figure_lines(spectrum=None, fit=None, color=None):
    """The two lines of the stack figure, checked: the thickness in points of
    the spectrum (1 when None) and of the fit drawn over it (0.4 when None),
    and the colour of the fit (the red it always had when None; a colour
    name such as ``green``, or ``#rrggbb``).  A ValueError carries a message
    for the user."""
    from matplotlib.colors import is_color_like
    lo, hi = FIGURE_LINE_RANGE
    out = []
    for word, value, default in (("spectrum", spectrum, FIGURE_LINES[0]),
                                 ("fit", fit, FIGURE_LINES[1])):
        if value is None or (isinstance(value, str) and not value.strip()):
            out.append(default)
            continue
        try:
            w = float(value)
        except (TypeError, ValueError):
            w = float("nan")
        if not (lo <= w <= hi):
            raise ValueError(f"line: the thickness of the {word} in points, from {lo:g} to {hi:g}")
        out.append(w)
    if color is None or not str(color).strip():
        out.append(FIGURE_LINES[2])
    else:
        c = str(color).strip().lower()
        if not is_color_like(c):
            raise ValueError(f'line: "{color}" is not a colour (use a name such as red, green '
                             "or blue, or #rrggbb)")
        out.append(c)
    return tuple(out)


def figure_unit(unit=None):
    """The unit the temperatures of the stack figure are written in, checked:
    "K" (also for None, "kelvin") or "C" ("celsius", "°C").  The spectra of
    a column are named in kelvin either way; only what is written changes."""
    if unit is None:
        return FIGURE_UNIT
    u = str(unit).strip().lower().replace("\u00b0", "").replace("deg", "").strip(" .")
    if u in ("k", "kelvin", "kelvins"):
        return "K"
    if u in ("c", "celsius"):
        return "C"
    raise ValueError("unit: the temperatures are written in kelvin or in degrees Celsius "
                     "(unit: K or unit: C)")


def figure_width(width=None):
    """The width of the stack figure in inches, checked.  ``width`` is a
    number of inches, or text: a number alone or followed by ``in`` is in
    inches, followed by ``cm`` in centimetres ("8.9 cm").  None gives 3.3 in,
    one journal column.  A ValueError carries a message for the user."""
    lo, hi = FIGURE_WIDTH_RANGE
    how = (f"width: the width of the figure, from {lo:g} to {hi:g} in, in inches or, "
           "written with cm, in centimetres (width: 3.5 or width: 8.9 cm)")
    if width is None or (isinstance(width, str) and not width.strip()):
        return FIGURE_WIDTH
    scale = 1.0
    if isinstance(width, str):
        m = re.fullmatch(r"\s*([0-9]*\.?[0-9]+)\s*(in|inch|inches|cm)?\s*", width, re.I)
        if not m:
            raise ValueError(how)
        width = m.group(1)
        if (m.group(2) or "").lower() == "cm":
            scale = 1.0 / 2.54
    try:
        w = float(width) * scale
    except (TypeError, ValueError):
        raise ValueError(how) from None
    if not (lo - 1e-9 <= w <= hi + 1e-9):
        raise ValueError(how)
    return w


def _column_sources(col):
    """The regions a column of spectra shows: one, or the several of a merged
    column (``col["merge"]``), each a dict with "fit", or "name" and "curves"."""
    return list(col["merge"]) if "merge" in col else [col]


def _column_name(col):
    """The name of the region a column shows; of a merged column, the names
    of its regions joined by +."""
    if "merge" in col:
        return " + ".join(_column_name(src) for src in col["merge"])
    return col.get("name") or col["fit"].model.spec.name


def _column_trace(col, T):
    """(ppm, data, fit) of the spectrum at T for a region column, or None when
    the region has none.  From the fit when the column carries one; otherwise
    from its "curves", the fitted curves a saved session holds for the region:
    dicts with T, ppm, data and fit, of which the one recorded at T is taken."""
    if "fit" in col:
        return _fit_trace(col["fit"], T)
    best = None
    for c in col.get("curves") or []:
        d = abs(float(c["T"]) - float(T))
        if d <= 0.3 and (best is None or d < best[0]):
            best = (d, c)
    if best is None:
        return None
    c = best[1]
    return (np.asarray(c["ppm"], float), np.asarray(c["data"], float),
            np.asarray(c["fit"], float))


def _stretches(parts, spectrum, lim, tol):
    """The measured spectrum outside the regions of a merged column, as a
    list of (ppm, data) to draw without a fit: between two regions that do
    not touch and, when the axis has limits, from the outermost regions out
    to the limits.  ``parts`` are the (ppm, data, fit) of the regions at one
    temperature, ``spectrum`` the (ppm, data) they were cut from, or None
    (nothing is drawn then), ``lim`` the limits of the axis (downfield,
    upfield) or None.  Returns None when there is such a stretch to draw but
    the regions are not pieces of this spectrum, their points not being found
    in it within ``tol``: it was processed again since the fit."""
    if spectrum is None:
        return []
    sx, sy = (np.asarray(v, float) for v in spectrum)
    order = np.argsort(sx)
    sx, sy = sx[order], sy[order]
    ends = []
    for x, yd, _ in parts:
        i, j = int(np.argmin(x)), int(np.argmax(x))
        ends.append((float(x[i]), float(yd[i]), float(x[j]), float(yd[j])))
    ends.sort()
    # (from, the height there, to, the height there); no height at a limit
    spans = []
    if lim is not None and ends[0][0] > lim[1]:
        spans.append((lim[1] - 5e-6, None, ends[0][0], ends[0][1]))
    reach, y_reach = ends[0][2], ends[0][3]
    for lo, y_lo, hi, y_hi in ends[1:]:
        if lo > reach:
            spans.append((reach, y_reach, lo, y_lo))
        if hi > reach:
            reach, y_reach = hi, y_hi
    if lim is not None and reach < lim[0]:
        spans.append((reach, y_reach, lim[0] + 5e-6, None))
    if not spans:
        return []
    if sx.size < 2:
        return None
    # every point of a region is a point of the spectrum (a session keeps its
    # curves to the fifth decimal of a ppm, and not every point of a long one)
    for x, yd, _ in parts:
        k = np.clip(np.searchsorted(sx, x), 1, sx.size - 1)
        k = np.where(np.abs(sx[k - 1] - x) <= np.abs(sx[k] - x), k - 1, k)
        if float(np.max(np.abs(sx[k] - x))) > 2e-5 or float(np.max(np.abs(sy[k] - yd))) > tol:
            return None
    out = []
    for a, ya, b, yb in spans:
        inside = (sx > a) & (sx < b)
        bx, by = sx[inside], sy[inside]
        if ya is not None:
            bx, by = np.concatenate([[a], bx]), np.concatenate([[ya], by])
        if yb is not None:
            bx, by = np.concatenate([bx, [b]]), np.concatenate([by, [yb]])
        if bx.size >= 2:
            out.append((bx, by))
    return out


def _column_spectrum(col, T):
    """(ppm, data) of the measured spectrum at T that a merged column carries
    in "spectra", or None."""
    best = None
    for sp in col.get("spectra") or []:
        d = abs(float(sp["T"]) - float(T))
        if d <= 0.3 and (best is None or d < best[0]):
            best = (d, sp)
    return None if best is None else (best[1]["ppm"], best[1]["data"])


def _column_axis(col):
    """The chemical-shift axis asked for a region column, checked:
    ``((downfield, upfield), step)``, each None when not asked for.  ``xlim``
    holds the two limits in ppm, in either order; ``tick`` the distance
    between ticks."""
    xlim, tick = col.get("xlim"), col.get("tick")
    name = "merge" if "merge" in col else _column_name(col)
    lim = step = None
    if xlim is not None:
        try:
            a, b = (float(v) for v in xlim)
        except (TypeError, ValueError):
            a = b = float("nan")
        if not (np.isfinite(a) and np.isfinite(b)) or a == b:
            raise ValueError(f"{name}: the limits of the axis are two different chemical shifts in ppm")
        lim = (max(a, b), min(a, b))
    if tick is not None:
        try:
            step = float(tick)
        except (TypeError, ValueError):
            step = float("nan")
        if not (np.isfinite(step) and step > 0):
            raise ValueError(f"{name}: the tick step is a positive number of ppm")
        if lim is not None and (lim[0] - lim[1]) / step > FIGURE_MAX_TICKS:
            raise ValueError(f"{name}: a tick every {step:g} ppm from {lim[0]:g} to {lim[1]:g} ppm "
                             f"makes more than {FIGURE_MAX_TICKS} ticks")
    return lim, step


def _tick_decimals(step):
    """Decimals a tick label needs for this step: 0.1 -> 1, 0.05 -> 2, 1 -> 0."""
    from decimal import Decimal
    return max(0, min(6, -Decimal(repr(float(step))).normalize().as_tuple().exponent))


def _stack_rc(font):
    """The publication settings at this font size.  In the vector formats the
    text stays text (not outlines), so it can be edited in a drawing program."""
    rc = dict(PUB_RC)
    for key in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize",
                "legend.fontsize"):
        rc[key] = font
    rc.update({"svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    return rc


def write_stack_figure(columns, outdir, name=None, width_in=None, font=None, formats=None,
                       spectrum=None, fit=None, color=None, unit=None):
    """The stack figure (see ``_draw_stack`` for ``columns``) written to
    ``outdir`` once in every format asked for, as ``<stem>.<format>``; the
    options are those of ``figure_options``, ``figure_lines``,
    ``figure_width`` (``width_in``: 3.3 in when None) and ``figure_unit``
    (``unit``: the temperatures are written in kelvin, or in degrees Celsius
    with "C").  Returns a dict: ``files``, the
    paths written, in the order asked for; ``png``, the figure as PNG bytes
    for a preview (the PNG file itself when one was written); ``missing``,
    the temperatures that had no spectrum, per region column."""
    import io
    stem, font, formats = figure_options(name, font, formats)
    lines = figure_lines(spectrum, fit, color)
    unit = figure_unit(unit)
    width_in = figure_width(width_in)
    files, png = [], None
    with plt.rc_context(_stack_rc(font)):
        fig, missing = _draw_stack(columns, width_in, font, lines, unit)
        try:
            for fmt in formats:
                path = os.path.join(outdir, f"{stem}.{fmt}")
                fig.savefig(path, format=fmt, **_SAVE_KW.get(fmt, {}))
                files.append(path)
            if "png" in formats:
                with open(files[formats.index("png")], "rb") as fh:
                    png = fh.read()
            else:
                buf = io.BytesIO()
                fig.savefig(buf, format="png")
                png = buf.getvalue()
        finally:
            plt.close(fig)
    return {"files": files, "png": png, "missing": missing}


def plot_stack_figure(columns, outpath, width_in=None, font=None, spectrum=None, fit=None,
                      color=None, unit=None):
    """The stack figure in one file, ``outpath``, whose extension gives the
    format.  Returns the temperatures that had no spectrum, per region
    column."""
    font = figure_options(None, font)[1]
    lines = figure_lines(spectrum, fit, color)
    unit = figure_unit(unit)
    width_in = figure_width(width_in)
    with plt.rc_context(_stack_rc(font)):
        fig, missing = _draw_stack(columns, width_in, font, lines, unit)
        try:
            fig.savefig(outpath)
        finally:
            plt.close(fig)
    return missing


def _draw_stack(columns, width_in, font, lines=FIGURE_LINES, unit=FIGURE_UNIT):
    """Publication stack of fitted spectra: one column per region, the
    chosen temperatures bottom to top, data in black, fit in red, the
    temperature at the left of each trace.  ``columns`` is a list of dicts:
    {"fit": RegionFit, "temps": [T, ...], "hide": [bool, ...]} for a region
    column (a hidden entry gets no label), or {"labels": [T, ...]} for a
    narrow column carrying only the temperatures, in which case no spectrum
    is labelled.  In place of "fit" a region column may carry "name" and
    "curves", the fitted curves a saved session holds (see ``_column_trace``),
    so that a figure can be made from a session without fitting again.  A
    region column may also carry "xlim", the two limits of
    its chemical-shift axis in ppm, and "tick", the distance between its
    ticks; without them the axis spans the region and the ticks are chosen
    automatically.  A merged column, {"merge": [region, region, ...], "temps",
    "hide"} with each region a dict holding "fit" or "name" and "curves",
    draws several regions on one chemical-shift axis: at each temperature
    their traces share one baseline and one scale, so that their heights
    compare as in the spectrum.  Its axis runs from the first region to the
    last or, with "xlim", between those limits; a region outside them is left
    out.  When the column carries "spectra" (dicts with T, ppm and data: the
    spectra the regions were cut from), the measured spectrum is drawn,
    without a fit, wherever the axis shows no region: between two regions
    that do not touch, and out to the limits.  Without them those stretches
    stay empty.  A merged column is as wide as that many columns.  Every trace is scaled to its own fitted maximum (the
    highest point shown, when limits cut the region); each region column has
    its own reversed ppm axis and no vertical axis.  ``font`` is the size of
    the text in points, ``lines`` the thickness of the spectrum, that of the
    fit and the colour of the fit.  To be called with the settings of ``_stack_rc(font)`` in force, and
    they must still be when the figure is saved.  Returns the figure and the
    temperatures that had no spectrum, per region drawn (one list for a
    plain column, one for each region of a merged column, in order)."""
    # the axes asked for are checked before a figure exists
    axis = [(None, None) if "labels" in c else _column_axis(c) for c in columns]
    ncol = max(len(columns), 1)
    nmax = max((len(c.get("temps") or c.get("labels") or []) for c in columns), default=1)
    # 0.55 in below the traces holds the tick labels and the axis label at
    # 9 pt: two lines of text, which grow or shrink with the font
    height = 0.50 * max(nmax, 2) + 0.55 + 2.4 * (font - FIGURE_FONT) / 72.0
    label_col = any("labels" in c for c in columns)
    # a merged column is as wide as the columns it replaces
    units = {i: len(_column_sources(c)) for i, c in enumerate(columns) if "labels" not in c}
    ratios = [0.16 if "labels" in c else float(units[i]) for i, c in enumerate(columns)]
    gap = 1.35
    lw_data, lw_fit, fit_color = lines
    missing = []
    fig, axes = plt.subplots(1, ncol, figsize=(float(width_in), height),
                             squeeze=False, gridspec_kw={"width_ratios": ratios})
    try:
        for ax, col, (lim, step) in zip(axes[0], columns, axis):
            if "labels" in col:
                # temperatures only, at the heights of the traces beside
                # them, left-aligned; the column is made exactly as wide as
                # the longest one below, so it ends against the spectra
                dec = col.get("decimals")
                for n, T in enumerate(col["labels"]):
                    ax.text(0.0, n * gap + 0.05, _t_label(T, dec, unit),
                            transform=ax.get_yaxis_transform(), ha="left",
                            va="bottom", fontsize=font)
                ax.set_xlim(0, 1)
                ax.set_ylim(-0.15, (len(col["labels"]) - 1) * gap + 1.2)
                ax.axis("off")
                continue
            temps = col["temps"]
            hide = list(col.get("hide") or [False] * len(temps))
            sources = _column_sources(col)
            lost, traces = [[] for _ in sources], []
            for T, h in zip(temps, hide):
                parts = [_column_trace(src, T) for src in sources]
                for k, tr in enumerate(parts):
                    if tr is None:
                        lost[k].append(T)
                parts = [tr for tr in parts if tr is not None]
                if parts:
                    traces.append((T, h, parts))
            xlo, xhi = np.inf, -np.inf
            for n, (T, h, parts) in enumerate(traces):
                # scale by the fitted curve, not the data: a noise spike is
                # not the height of the signal.  The regions of a merged
                # column share the baseline and the scale: they are parts of
                # one spectrum.
                base = float(np.median(parts[0][2] if len(parts) == 1
                                       else np.concatenate([yf for _, _, yf in parts])))
                if lim is not None:
                    # only what lies between the limits is drawn, and it is
                    # scaled to its own highest point; the baseline is still
                    # that of the whole region
                    # (half a unit of the fifth decimal of slack: a session
                    # holds its curves rounded there, and a point sitting on a
                    # limit must be in or out the same way from either source)
                    cut = []
                    for x, yd, yf in parts:
                        keep = (x <= lim[0] + 5e-6) & (x >= lim[1] - 5e-6)
                        if int(keep.sum()) >= 2:
                            cut.append((x[keep], yd[keep], yf[keep]))
                    if not cut:
                        hi_ = max(float(x.max()) for x, _, _ in parts)
                        lo_ = min(float(x.min()) for x, _, _ in parts)
                        if "merge" in col:
                            raise ValueError(
                                f"merge: no fitted region lies between {lim[0]:g} and {lim[1]:g} ppm "
                                f"({_column_name(col)}: from {hi_:.3f} to {lo_:.3f} ppm)")
                        raise ValueError(
                            f"{_column_name(col)}: no data between {lim[0]:g} and {lim[1]:g} ppm "
                            f"(the region runs from {hi_:.3f} to {lo_:.3f} ppm)")
                    parts = cut
                top = max(float(np.max(yf) - base) for _, _, yf in parts)
                if not top > 0:
                    top = 1.0
                off = n * gap
                for x, yd, yf in parts:
                    # the experimental trace must stay visible under the fit, as
                    # on the page: black wider than the red line drawn over it
                    ax.plot(x, (yd - base) / top + off, color="black", lw=lw_data, zorder=2)
                    ax.plot(x, (yf - base) / top + off, color=fit_color, lw=lw_fit, zorder=3)
                    xlo, xhi = min(xlo, float(x.min())), max(xhi, float(x.max()))
                if "merge" in col:
                    # outside the fitted regions, the measured spectrum where
                    # the column carries it: between regions that do not
                    # touch, and out to the limits of the axis when it has
                    # some.  A signal there taller than the fitted ones is cut
                    # off at the height of the row: it is not what the figure
                    # is about, and must not run into the row above.
                    extra = _stretches(parts, _column_spectrum(col, T), lim, 0.005 * top)
                    if extra is None:
                        raise ValueError(
                            f"merge: the spectrum at {T:g} K has changed since the fit (the spectra "
                            "were processed again): fit again, then make the figure")
                    for bx, by in extra:
                        ax.plot(bx, np.clip((by - base) / top, -0.15, 1.2) + off,
                                color="black", lw=lw_data, zorder=2)
                if not h and not label_col:
                    # behind the traces: a white box in front of them cut a
                    # notch out of the baseline where the label sat
                    ax.text(0.02, off + 0.05, _t_label(T, None, unit),
                            transform=ax.get_yaxis_transform(),
                            ha="left", va="bottom", fontsize=font, zorder=1)
            if np.isfinite(xlo):
                ax.set_xlim(xhi, xlo)
                ax.set_ylim(-0.15, (len(traces) - 1) * gap + 1.2)
            if lim is not None:
                ax.set_xlim(*lim)
            if step is not None:
                from matplotlib.ticker import FormatStrFormatter, MultipleLocator
                ax.xaxis.set_major_locator(MultipleLocator(step))
                ax.xaxis.set_major_formatter(FormatStrFormatter(f"%.{_tick_decimals(step)}f"))
            ax.set_yticks([])
            for side in ("left", "right", "top"):
                ax.spines[side].set_visible(False)
            ax.tick_params(axis="x", direction="in", length=3, width=0.8)
            ax.set_xlabel("$\\delta$ (ppm)")
            missing.extend(lost)
        fig.tight_layout(pad=0.3, w_pad=0.4)
        if ncol > 1:
            # Place the columns by hand: tight_layout leaves room for the
            # end tick labels, which a stack with inward ticks does not
            # need.  2 mm between columns of spectra; a column of
            # temperatures is exactly as wide as its longest label and
            # touches the column after it.
            fig.canvas.draw()
            ren = fig.canvas.get_renderer()
            pos = [ax.get_position() for ax in axes[0]]
            left, right = pos[0].x0, pos[-1].x1
            bottom, height = pos[0].y0, pos[0].height
            gap = 2.0 / 25.4 / float(width_in)
            wlab = {}
            for i, (ax, col) in enumerate(zip(axes[0], columns)):
                if "labels" in col:
                    px = max((t.get_window_extent(ren).width for t in ax.texts), default=0.0)
                    wlab[i] = px / (fig.dpi * float(width_in)) + 0.2 / 25.4 / float(width_in)
            # An axis whose limits or ticks were asked for usually has a tick
            # at each end, and its label reaches past the column: how far, in
            # pixels, to the left and to the right.
            over = {}
            for i, ax in enumerate(axes[0]):
                if axis[i] == (None, None):
                    continue
                box = ax.get_window_extent(ren)
                hi, lo = max(ax.get_xlim()), min(ax.get_xlim())
                eps = 1e-6 * (hi - lo)
                ext = [t.label1.get_window_extent(ren) for t in ax.xaxis.get_major_ticks()
                       if lo - eps <= t.get_loc() <= hi + eps and t.label1.get_text()]
                over[i] = (max([box.x0 - e.x0 for e in ext] + [0.0]),
                           max([e.x1 - box.x1 for e in ext] + [0.0]))
            n_reg = sum(1 for c in columns if "labels" not in c)
            # the space before column i: none after a column of temperatures,
            # 2 mm otherwise, more where two end labels would run into each other
            gaps = [0.0] * ncol
            for i in range(1, ncol):
                if "labels" in columns[i - 1]:
                    continue
                gaps[i] = gap
                if over and "labels" not in columns[i]:
                    need = (over.get(i - 1, (0.0, 0.0))[1] + over.get(i, (0.0, 0.0))[0]) \
                        / (fig.dpi * float(width_in)) + 1.0 / 25.4 / float(width_in)
                    gaps[i] = max(gap, need)
            # the width of one plain column; a merged column takes one per region
            n_unit = sum(units.values())
            if over:
                w_reg = (right - left - sum(wlab.values()) - sum(gaps)) / max(n_unit, 1)
            else:
                n_gaps = sum(1 for i in range(1, ncol) if "labels" not in columns[i - 1])
                w_reg = (right - left - sum(wlab.values()) - gap * n_gaps) / max(n_unit, 1)
            if w_reg * float(width_in) < 0.3:
                raise ValueError(f"width: {float(width_in):.3g} in is too narrow for {n_reg} "
                                 f"column{'s' if n_reg != 1 else ''} of spectra: give the figure more width")
            x = left
            for i, ax in enumerate(axes[0]):
                x += gaps[i]
                w = wlab[i] if i in wlab else w_reg * units[i]
                ax.set_position([x, bottom, w, height])
                x += w
    except Exception:
        plt.close(fig)
        raise
    return fig, missing


def plot_stack(specs, outpath, windows=None):
    fig, ax = plt.subplots(figsize=(9, 6))
    for i, s in enumerate(specs):
        y = s.intensity / (np.max(np.abs(s.intensity)) or 1.0)
        ax.plot(s.ppm, y + 0.55 * i, lw=0.7)
        ax.text(ax.get_xlim()[0], 0.55 * i + 0.06, f" {s.temperature:.1f} K",
                fontsize=7, va="bottom")
    for w in windows or []:
        ax.axvspan(min(w), max(w), color="crimson", alpha=0.10)
    ax.invert_xaxis()
    ax.set_xlabel("ppm")
    ax.set_yticks([])
    ax.set_title("Variable-temperature stack (shaded = fitted windows)")
    fig.tight_layout()
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------
def summarise(fit, tmc=None, units=None, r2sens=None) -> str:
    m = fit.model
    u = get_units(units or U_DEFAULT)
    r, lin = fit.eyring_global, fit.eyring_linear
    L = []
    add = L.append
    add(f"REGION: {m.spec.name}")
    Tall = fit.theta_independent_T
    if getattr(m.spec, "exchange_mode", "classical") == "conformers":
        js = [f"{n[7:]} = {v:.2f} Hz" for n, v in zip(m.pnames, fit.theta_eyring)
              if n.startswith("J_conf[")]
        add("  conformers (density matrix): one coupled spin system at its own "
            f"shifts in each of {m.nP} conformers, "
            + ", ".join(f"{lab}: sites {[m.spec.sites[q].label for q in g]}"
                        for lab, g in zip(m.species_labels, m.conf))
            + ("; fitted J " + ", ".join(js) if js else ""))
    if getattr(m.spec, "exchange_mode", "classical") == "mutual":
        js = [f"{n[9:]} = {v:.2f} Hz" for n, v in zip(m.pnames, fit.theta_eyring)
              if n.startswith("J_mutual[")]
        add("  mutual exchange (density matrix): the sites are one coupled "
            "spin system permuted by the event"
            + ("; fitted J " + ", ".join(js) if js else "")
            + (f"; permutation {list(m.spec.permutation)}"
               if m.spec.permutation is not None else ""))
    add(f"  window {m.spec.ppm_window[0]}-{m.spec.ppm_window[1]} ppm, "
        f"{m.nS} sites, {len(Tall)} temperatures "
        f"({Tall.min():.1f}-{Tall.max():.1f} K); "
        f"{m.nT} used for the Eyring analysis")
    add("")
    add("  rate constants from the per-temperature lineshape fit")
    add(f"    {'T / K':>8} {'k / s^-1':>12} {'± ':>10}  "
        f"{'dG!(T) / ' + u.energy:>16} {'rmse':>9}")
    Tall = fit.theta_independent_T
    dg = dg_from_k(Tall, fit.k_per_T)
    used = set(np.round(fit.diagnostics.get("temperatures_used_K", Tall), 4))
    dead = _killed_mask(fit)
    for i in range(len(Tall)):
        flag = ("" if round(float(Tall[i]), 4) in used else
                "   (killed: not in the fit)" if dead[i] else "   (excluded)")
        add(f"    {Tall[i]:8.2f} {fit.k_per_T[i]:12.4g} "
            f"{fit.k_err[i]:10.3g}  {u.fe(dg[i]):>16} "
            f"{fit.rmse[i]:9.3g}{flag}")
    if dead.any():
        add("    killed spectra are left out of the fit altogether, as if they "
            "were not in the data;")
        add("    their rates above come from a fit of each one alone, with the "
            "shifts and widths")
        add("    of the others held, and are shown for information only")
    add("")
    add(f"  ACTIVATION PARAMETERS  [{r.source}]")
    add(f"    dH! = {u.fe(r.dH):>8} ± {u.ee(r.dH_err)} {u.energy}")
    add(f"    dS! = {u.fs(r.dS):>8} ± {u.se(r.dS_err)} {u.entropy}")
    add(f"    corr(dH!, dS!) = {r.correlation:+.4f}")
    add(f"    dG!(298.15 K) = {u.fe(r.dG_298)} ± {u.ee(r.dG_298_err)} "
        f"{u.energy}")
    add(f"    dG!({r.T_best:.1f} K) = {u.fe(r.dG_best)} ± "
        f"{u.ee(r.dG_best_err)} {u.energy}   <- best-determined temperature")
    if fit.vant_hoff_global:
        add("")
        add("  GROUND-STATE THERMODYNAMICS (van 't Hoff, from the populations)")
        for g, l in zip(fit.vant_hoff_global, fit.vant_hoff_linear):
            add(f"    {g.pair}   [{g.source}]")
            add(f"      dH0 = {u.fe(g.dH):>8} ± {u.ee(g.dH_err)} {u.energy}")
            add(f"      dS0 = {u.fs(g.dS):>8} ± {u.se(g.dS_err)} {u.entropy}")
            add(f"      corr(dH0, dS0) = {g.correlation:+.4f}")
            add(f"      dG0(298.15 K) = {u.fe(g.dG_298)} ± "
                f"{u.ee(g.dG_298_err)} {u.energy}")
            add(f"      dG0({g.T_best:.1f} K) = {u.fe(g.dG_best)} ± "
                f"{u.ee(g.dG_best_err)} {u.energy}   <- best-determined "
                f"temperature")
            add(f"      cross-check [{l.source}]: dH0 = {u.fe(l.dH)} ± "
                f"{u.ee(l.dH_err)}, dS0 = {u.fs(l.dS)} ± {u.se(l.dS_err)}, "
                f"dG0(298) = {u.fe(l.dG_298)}")
            if g.lnK is not None:
                add(f"      {'T / K':>8} {'K = p_j/p_0':>12} {'±':>9} "
                    f"{'p_0':>7} {'p_j':>7}")
                Tall2 = fit.theta_independent_T
                for i in range(len(Tall2)):
                    K = float(np.exp(g.lnK[i]))
                    eK = float(K * g.lnK_err[i])
                    p0 = 1.0 / (1.0 + K)
                    add(f"      {Tall2[i]:8.2f} {K:12.4g} {eK:9.3g} "
                        f"{p0:7.3f} {1 - p0:7.3f}")
        if fit.eyring_reverse is not None:
            r2v = fit.eyring_reverse
            add("")
            add(f"  REVERSE STEP ({m.spec.sites[1].label}->"
                f"{m.spec.sites[0].label}) [{r2v.source}]")
            add(f"    dH! = {u.fe(r2v.dH):>8} ± {u.ee(r2v.dH_err)} "
                f"{u.energy}")
            add(f"    dS! = {u.fs(r2v.dS):>8} ± {u.se(r2v.dS_err)} "
                f"{u.entropy}")
            add(f"    dG!(298.15 K) = {u.fe(r2v.dG_298)} ± "
                f"{u.ee(r2v.dG_298_err)} {u.energy}")
            add(f"    dG!({r2v.T_best:.1f} K) = {u.fe(r2v.dG_best)} ± "
                f"{u.ee(r2v.dG_best_err)} {u.energy}")

    add("")
    add(f"  cross-check [{lin.source}]")
    add(f"    dH! = {u.fe(lin.dH):>8} ± {u.ee(lin.dH_err)} {u.energy}   "
        f"dS! = {u.fs(lin.dS):>7} ± {u.se(lin.dS_err)} {u.entropy}   "
        f"dG!(298) = {u.fe(lin.dG_298)} {u.energy}")
    chi_i = fit.diagnostics.get("chi2_independent")
    chi_g = fit.diagnostics.get("chi2_global")
    if chi_i and chi_g:
        add(f"    chi2 of the global fit / chi2 of the independent "
            f"per-temperature fits = {chi_g / chi_i:.3f}")
    if r2sens:
        add("")
        add(f"  systematic error in 1/T2 (the intrinsic linewidth), "
            f"±{r2sens['frac'] * 100:.0f}%")
        add(f"    moves dH!      by {u.fe(r2sens['dH_shift'])} {u.energy}")
        add(f"    moves dS!      by {u.fs(r2sens['dS_shift'])} {u.entropy}")
        add(f"    moves dG!(298) by {u.fe(r2sens['dG_298_shift'])} {u.energy}")
        add(f"    moves dG!({r2sens['T_best']:.0f})  by "
            f"{u.fe(r2sens['dG_best_shift'])} {u.energy}")
        add("    per tab, k changes by a factor of:")
        rat = r2sens.get("hi", {}).get("k_ratio") or []
        Tall2 = fit.theta_independent_T
        add("      " + "  ".join(f"{t:.0f}K x{v:.2f}"
                                 for t, v in zip(Tall2, rat)))
        add("    An error here is subtracted straight from k, so it bites "
            "hardest")
        add("    where exchange broadening is smallest -- the cold end -- and "
            "therefore")
        add("    tilts the Eyring line rather than shifting it.")

    if tmc:
        add("")
        add(f"  temperature calibration (random {tmc['sigma_T_random']} K, "
            f"systematic {tmc['sigma_T_systematic']} K), propagated to first order")
        add(f"    adds  ±{u.ee(tmc['sd_dH'])} {u.energy} to dH!, "
            f"±{u.se(tmc['sd_dS'])} {u.entropy} to dS!, "
            f"±{u.ee(tmc['sd_dG_298'])} {u.energy} to dG!(298)")

    add("")
    warn, note = [], []
    mis = fit.diagnostics.get("max_misfit")
    if mis is not None and np.isfinite(mis) and mis > 3.0:
        ratios = np.array(fit.diagnostics.get("misfit_ratio") or [], float)
        if ratios.size == np.size(Tall):          # the retained spectra only
            ratios = np.where(_killed_mask(fit), np.nan, ratios)
        worst = (Tall[int(np.nanargmax(ratios))]
                 if ratios.size and np.isfinite(ratios).any() else float("nan"))
        ncpl = sum(len(s.couplings or []) for s in m.spec.sites)
        stated = [str(getattr(s, "multiplicity", "") or "").strip().lower()
                  for s in m.spec.sites]
        causes = []
        if ncpl:
            causes.append("the J values or multiplicity may be wrong")
        elif all(x == "s" for x in stated) and stated:
            pass          # singlets, stated as such -- do not blame coupling
        else:
            causes.append("no multiplicity is set for any site, so each signal "
                          "is fitted as a singlet -- if these are multiplets, "
                          "say so in the mult box")
        if not m.spec.fit_shift_offset:
            causes.append("referencing drift between tabs is not being "
                          "modelled (fit_shift_offset is off, and no "
                          "alignment peak may be set)")
        causes.append("the window may clip the signal, or contain a peak that "
                      "is not part of the exchange")
        severity = ("the rate constants from that tab should not be trusted"
                    if mis > 10 else
                    "worth checking that tab's panel before relying on it")
        warn.append(
            f"the residual is {mis:.1f}x the noise at {worst:.0f} K, where a "
            f"fit that describes the data gives about 1. Possible causes: "
            + "; ".join(causes) + f". {severity}.")
    # The global fit constrains the rates to one Eyring line.  If the spectra
    # are then described markedly worse than by the independent per-tab fits,
    # the per-tab rates do not lie on a line under the current assumptions
    # (most often the intrinsic linewidth imposed from a reference peak), and
    # the global result is a compromise rather than a measurement.
    chi_i = fit.diagnostics.get("chi2_independent")
    chi_g = fit.diagnostics.get("chi2_global")
    if chi_i and chi_g and chi_g > 1.2 * chi_i:
        warn.append(
            f"the global fit (shared dH!, dS!) describes the spectra "
            f"{100 * (chi_g / chi_i - 1):.0f}% worse than the independent "
            f"per-temperature fits, so the rates are not consistent with one "
            f"straight Eyring line under the current assumptions; the global "
            f"and regression values of dH! differ ({u.fe(r.dH)} vs "
            f"{u.fe(lin.dH)} {u.energy}). Check how 1/T2 is set (reference "
            f"peak width, 1/T2 mode) and the fit panels before quoting either")
    for key, why in (
            ("no_signal_temperatures_K",
             "no signal in this window (peak height below 5% of the other "
             "spectra), so the spectrum was set aside. A spectrum referenced "
             "away from the rest can be moved under Preprocessing"),
            ("unfittable_temperatures_K",
             "the model cannot describe this spectrum (residual more than 5x "
             "the others'), so it was excluded from the analysis. Check the "
             "spectrum and its position")):
        ts = fit.diagnostics.get(key) or []
        if ts:
            warn.append(", ".join(f"{t:.0f} K" for t in ts) + ": " + why)
    out = fit.diagnostics.get("outlier_temperatures_K") or []
    fac = fit.diagnostics.get("outlier_factors") or []
    if out:
        detail = ", ".join(
            f"{t:.0f} K (k off by a factor of {f:.1f})"
            for t, f in zip(out, fac or [float('nan')] * len(out)))
        warn.append(
            f"{detail} — that is far more than the scatter of the other "
            "points. Check the fit panel for that tab: a stray point is "
            "usually a bad spectrum, a mis-recorded temperature, or a window "
            "that clips the signal")
    kc = fit.diagnostics["kc_estimate"]
    d = fit.diagnostics
    if not d.get("coalescence_reached", True):
        warn.append(
            f"the series stops short of coalescence: the fastest rate reached "
            f"is {d.get('k_max_over_kc', float('nan')):.2f} x k_c "
            f"(k_c ~ {kc:.0f} s^-1). Rates below coalescence come only from "
            "line broadening, which is the least precise part of the "
            "lineshape")
    elif not d.get("coalescence_passed", True):
        note.append(
            f"the series reaches coalescence but does not go far past it "
            f"(fastest rate {d.get('k_max_over_kc', float('nan')):.1f} x "
            f"k_c ~ {kc:.0f} s^-1). A tab or two hotter, where the collapsed "
            "line narrows again, would tighten dH! and dS! considerably")
    span = m.T.max() - m.T.min()
    if span < 40:
        note.append(f"the temperature range is only {span:.0f} K, so dS! rests "
                    "on a short lever arm and its error is correspondingly "
                    "large")
    # The dH!/dS! correlation is reported as a number with the covariance;
    # it does not need a paragraph.  An earlier version of this note claimed
    # that shifting dH! by 1 kcal/mol along the correlation ridge "fits the
    # data equally well", which is wrong: dH! comes from the slope and is
    # typically determined to a few hundredths, so 1 kcal/mol is tens of
    # sigma and ruins the fit.  What is invariant along the ridge is dG! at
    # the pivot temperature, not the quality of the fit -- and that is already
    # shown, with its own much smaller error.
    if 298.15 < Tall.min() or 298.15 > Tall.max():
        note.append("298.15 K is outside the measured range, so dG!(298) is "
                    "an extrapolation")
    for w in warn:
        add(f"  ! {w}")
    for n in note:
        add(f"  i {n}")
    L.extend(_process_lines(fit, u))
    return "\n".join(L)


def _process_lines(fit, u):
    """One line per kinetic process, when there is more than one."""
    procs = getattr(fit, "procs", None) or []
    if len(procs) < 2:
        return []
    out = ["", "Kinetic processes (global lineshape fit):"]
    labels = [s.label for s in fit.model.spec.sites]
    for p, pr in enumerate(procs, start=1):
        pairs = ", ".join(f"{labels[a]}<->{labels[b]}" for a, b in pr["pairs"]) \
            if pr["pairs"] else "all sites"
        g = pr["eyring_global"]
        out.append(f"  process {p} ({pairs}): dH! = {u.fe(g.dH)}, "
                   f"dS! = {u.fs(g.dS)}, dG!(298.15) = {u.fe(g.dG_298)}, "
                   f"{int(np.sum(pr['used']))} temperatures")
    return out


def write_outputs(fit, outdir, tmc=None, units=None, line="global",
                  killed=None, killed_vh=None, sigma_T=(0.5, 1.0), r2sens=None,
                  shown=None, shown_vh=None):
    """The files of one region: rates CSV, results JSON (with the error
    budgets the figures quote), the fits, Eyring, free-energy, van 't Hoff
    and population figures.  ``line``, ``sigma_T`` and ``r2sens`` describe
    the page's state, and ``shown`` / ``shown_vh`` list the temperatures on
    its Eyring and van 't Hoff lines (``killed`` / ``killed_vh`` are the
    older, kill-only way to say it), so the figures show what the page
    shows."""
    u = get_units(units or U_DEFAULT)
    ey_rows = eyring_budget(fit, line, killed, sigma_T, r2sens, shown)
    vh_rows = vh_budget(fit, killed_vh, sigma_T, shown_vh)
    ey_line = eyring_line(fit, line, killed, shown)
    vh_line = vant_hoff_line(fit, killed_vh, shown_vh)
    os.makedirs(outdir, exist_ok=True)
    name = fit.model.spec.name.replace("/", "-").replace(" ", "_")
    m = fit.model
    r = fit.eyring_global

    with open(os.path.join(outdir, f"{name}_rates.csv"), "w") as fh:
        fh.write(f"T_K,k_s-1,k_err_s-1,"
                 f"dG_act_{u.energy.replace('/', '_')},rmse,"
                 f"used_in_eyring\n")
        Tall = fit.theta_independent_T
        dg = dg_from_k(Tall, fit.k_per_T)
        used = set(np.round(fit.diagnostics.get("temperatures_used_K", Tall), 4))
        for i in range(len(Tall)):
            fh.write(f"{Tall[i]:.4f},{fit.k_per_T[i]:.6g},"
                     f"{fit.k_err[i]:.6g},{u.e(dg[i]):.5f},"
                     f"{fit.rmse[i]:.6g},"
                     f"{int(round(float(Tall[i]),4) in used)}\n")

    payload = {
        "region": m.spec.name,
        "ppm_window": list(m.spec.ppm_window),
        "ppm_windows": (None if not getattr(m.spec, "ppm_windows", None) else
                        {str(k): list(v) for k, v in m.spec.ppm_windows.items()}),
        # every energy below is in these units; the fitting core works in
        # kJ/mol and J/(mol K) and converts only here
        "units": {"energy": u.energy, "entropy": u.entropy, "name": u.name},
        "n_temperatures": m.nT,
        "temperatures_K": fit.theta_independent_T.tolist(),
        "k_s-1": fit.k_per_T.tolist(),
        "k_err_s-1": fit.k_err.tolist(),
        "global": {"dH": u.e(r.dH), "dH_err": u.e(r.dH_err),
                   "dS": u.s(r.dS), "dS_err": u.s(r.dS_err),
                   "correlation": r.correlation,
                   "dG_298": u.e(r.dG_298), "dG_298_err": u.e(r.dG_298_err),
                   "T_best_K": r.T_best, "dG_Tbest": u.e(r.dG_best),
                   "dG_Tbest_err": u.e(r.dG_best_err),
                   "cov_dH_dS_kJ_J": r.cov.tolist()},
        "vant_hoff": [
            {"pair": g.pair, "dH0": u.e(g.dH), "dH0_err": u.e(g.dH_err),
             "dS0": u.s(g.dS), "dS0_err": u.s(g.dS_err),
             "correlation": g.correlation,
             "dG0_298": u.e(g.dG_298), "dG0_298_err": u.e(g.dG_298_err),
             "T_best_K": g.T_best, "dG0_Tbest": u.e(g.dG_best),
             "dG0_Tbest_err": u.e(g.dG_best_err),
             "cov_dH0_dS0_kJ_J": g.cov.tolist(),
             "lnK": None if g.lnK is None else g.lnK.tolist(),
             "lnK_err": None if g.lnK_err is None else g.lnK_err.tolist(),
             "linear_regression": {"dH0": u.e(l.dH), "dS0": u.s(l.dS),
                                   "dG0_298": u.e(l.dG_298)}}
            for g, l in zip(fit.vant_hoff_global, fit.vant_hoff_linear)],
        "reverse_step": None if fit.eyring_reverse is None else {
            "dH": u.e(fit.eyring_reverse.dH),
            "dH_err": u.e(fit.eyring_reverse.dH_err),
            "dS": u.s(fit.eyring_reverse.dS),
            "dS_err": u.s(fit.eyring_reverse.dS_err),
            "dG_298": u.e(fit.eyring_reverse.dG_298),
            "dG_298_err": u.e(fit.eyring_reverse.dG_298_err)},
        "linear_regression": {"dH": u.e(fit.eyring_linear.dH),
                              "dS": u.s(fit.eyring_linear.dS),
                              "dG_298": u.e(fit.eyring_linear.dG_298)},
        "fitted_parameters": {n: float(v) for n, v in
                              zip(m.pnames, fit.theta_eyring)},
        "diagnostics": fit.diagnostics,
        "thermometry": tmc or None,
        # the Eyring values the page's boxes and the figures show: the
        # lineshape fit, or the regression once a line is chosen or a point
        # is killed on the page
        "eyring_line": dict(choice=_line_label(line, _stale(fit, killed, shown)), dH=u.e(ey_line.dH),
                            dH_err=u.e(ey_line.dH_err), dS=u.s(ey_line.dS),
                            dS_err=u.s(ey_line.dS_err), dG_298=u.e(ey_line.dG_298),
                            dG_298_err=u.e(ey_line.dG_298_err)),
        "vant_hoff_line": None if vh_line is None else dict(
                            dH0=u.e(vh_line.dH), dH0_err=u.e(vh_line.dH_err),
                            dS0=u.s(vh_line.dS), dS0_err=u.s(vh_line.dS_err),
                            dG0_298=u.e(vh_line.dG_298), dG0_298_err=u.e(vh_line.dG_298_err)),
        # the page's error budget tables, in these units; "combined" is the
        # uncertainty the figures quote
        "error_budget": {"eyring": _budget_json(ey_rows, u),
                         "vant_hoff": _budget_json(vh_rows, u)},
    }
    from .session import json_write
    with open(os.path.join(outdir, f"{name}_results.json"), "w") as fh:
        json_write(payload, fh, indent=2)

    plot_fits(fit, os.path.join(outdir, f"{name}_fits.png"))
    plot_eyring(fit, os.path.join(outdir, f"{name}_eyring.png"), units=u, line=line,
                killed=killed, sigma_T=sigma_T, r2sens=r2sens, shown=shown)
    plot_free_energy(fit, os.path.join(outdir, f"{name}_free_energy.png"), units=u,
                     line=line, killed=killed, sigma_T=sigma_T, r2sens=r2sens, shown=shown)
    plot_vant_hoff(fit, os.path.join(outdir, f"{name}_vanthoff.png"), units=u,
                   killed_vh=killed_vh, sigma_T=sigma_T, shown_vh=shown_vh)
    plot_populations(fit, os.path.join(outdir, f"{name}_populations.png"), units=u,
                     killed_vh=killed_vh, shown_vh=shown_vh)
    return payload
