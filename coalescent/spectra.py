"""Reading a multi-tab Excel workbook of variable-temperature NMR spectra."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass
class VTSpectrum:
    sheet: str
    temperature: float          # K
    ppm: np.ndarray             # ascending
    intensity: np.ndarray

    def window(self, lo_ppm: float, hi_ppm: float) -> "VTSpectrum":
        lo, hi = sorted((lo_ppm, hi_ppm))
        m = (self.ppm >= lo) & (self.ppm <= hi)
        if m.sum() < 20:
            raise ValueError(
                f"{self.sheet}: only {m.sum()} points in {lo}-{hi} ppm"
            )
        return VTSpectrum(self.sheet, self.temperature,
                          self.ppm[m].copy(), self.intensity[m].copy())


CSV_NAME_RE = re.compile(
    r"^(?P<name>.*?)[ _\-]*(?P<T>-?\d+(?:[.,]\d+)?)\s*(?:K|C|deg\w*)?$",
    re.IGNORECASE)


def split_csv_name(filename: str):
    """'sample_278.csv' -> ('sample', 278.0).

    The number at the end of the stem is the temperature; everything before
    it is the sample name, which is used to check that a series really is one
    series.  Returns (None, None) if there is no trailing number.
    """
    stem = os.path.splitext(os.path.basename(filename))[0]
    m = CSV_NAME_RE.match(stem.strip())
    if not m:
        return None, None
    name = m.group("name").strip(" _-")
    return name, float(m.group("T").replace(",", "."))


def read_xy_text(text: str):
    """Two numeric columns from text, whatever the delimiter or decimal mark."""
    rows_x, rows_y = [], []
    for line in text.splitlines():
        line = line.strip()
        if not line or line[0] in "#;%" and not line[0].isdigit():
            if not line or line.startswith("#"):
                continue
        parts = re.split(r"[\t,;]+|\s{1,}", line)
        parts = [p for p in parts if p]
        if len(parts) < 2:
            continue
        try:
            a = float(parts[0].replace(",", "."))
            b = float(parts[1].replace(",", "."))
        except ValueError:
            continue                      # header or comment line
        rows_x.append(a); rows_y.append(b)
    return np.asarray(rows_x, float), np.asarray(rows_y, float)


def load_csv_series(files, temperature_unit: str = "K"):
    """Build a VT series from one CSV per temperature.

    ``files`` is a sequence of (filename, text).  Returns
    ``(spectra, names)`` where ``names`` are the sample names parsed from the
    filenames -- the caller decides what to do when they are not all equal.
    """
    out, names = [], []
    for fname, text in files:
        name, T = split_csv_name(fname)
        if T is None:
            raise ValueError(
                f"cannot read a temperature from {fname!r}; name the files "
                "NAME_temperature.csv, e.g. sample_298.csv")
        x, y = read_xy_text(text)
        good = np.isfinite(x) & np.isfinite(y)
        x, y = x[good], y[good]
        if x.size < 20:
            raise ValueError(
                f"{fname}: found only {x.size} numeric rows -- the file needs "
                "two columns, chemical shift and intensity")
        order = np.argsort(x)
        if temperature_unit.upper().startswith("C"):
            T += 273.15
        out.append(VTSpectrum(os.path.basename(fname), T, x[order], y[order]))
        names.append(name or "")
    order = np.argsort([s.temperature for s in out])
    return [out[i] for i in order], [names[i] for i in order]


def parse_temperature(sheet_name: str, regex: str, unit: str = "K") -> float:
    m = re.search(regex, sheet_name)
    if not m:
        raise ValueError(
            f"could not read a temperature from sheet name {sheet_name!r} "
            f"with regex {regex!r}"
        )
    val = float(m.group("T") if "T" in (m.groupdict() or {}) else m.group(1))
    if unit.upper().startswith("C"):
        val += 273.15
    return val


def load_workbook(path: str,
                  temperature_regex: str = r"(?P<T>-?\d+(?:[.,]\d+)?)",
                  temperature_unit: str = "K",
                  temperature_map: dict[str, float] | None = None,
                  sheets: list[str] | None = None,
                  header: int | None = None) -> list[VTSpectrum]:
    """Read every tab as (chemical shift, intensity).

    ``header=None`` (default) means the sheets have no header row; set it to 0
    if row 1 holds column titles.  Rows that are not numeric in both columns
    are dropped, so a stray title row is tolerated either way.
    """
    book = pd.read_excel(path, sheet_name=None, header=header, engine="openpyxl")
    out: list[VTSpectrum] = []
    for name, df in book.items():
        if sheets is not None and name not in sheets:
            continue
        if df.shape[1] < 2:
            continue
        x = pd.to_numeric(df.iloc[:, 0], errors="coerce").to_numpy(float)
        y = pd.to_numeric(df.iloc[:, 1], errors="coerce").to_numpy(float)
        good = np.isfinite(x) & np.isfinite(y)
        x, y = x[good], y[good]
        if x.size < 20:
            continue
        order = np.argsort(x)
        x, y = x[order], y[order]

        if temperature_map and name in temperature_map:
            T = float(temperature_map[name])
        else:
            T = parse_temperature(name, temperature_regex, temperature_unit)
        out.append(VTSpectrum(name, T, x, y))

    if not out:
        raise ValueError(f"no usable sheets found in {path}")
    out.sort(key=lambda s: s.temperature)
    return out


# --------------------------------------------------------------------------
# preprocessing
# --------------------------------------------------------------------------
def als_baseline(y: np.ndarray, lam: float = 1e5, p: float = 0.001,
                 n_iter: int = 15) -> np.ndarray:
    """Asymmetric least-squares baseline (Eilers & Boelens)."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve

    n = y.size
    D = sparse.diags([1, -2, 1], [0, 1, 2], shape=(n - 2, n))
    DTD = lam * (D.T @ D)
    w = np.ones(n)
    z = y.copy()
    for _ in range(n_iter):
        W = sparse.spdiags(w, 0, n, n)
        z = spsolve((W + DTD).tocsc(), w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def normalise(spec: VTSpectrum, mode: str = "area") -> VTSpectrum:
    y = spec.intensity
    if mode == "area":
        s = np.trapz(y, spec.ppm)
        s = abs(s) if abs(s) > 0 else 1.0
    elif mode == "max":
        s = np.max(np.abs(y)) or 1.0
    else:
        s = 1.0
    return VTSpectrum(spec.sheet, spec.temperature, spec.ppm, y / s)


def align_to_reference(specs: list[VTSpectrum], ref_ppm: float,
                       search_ppm: float = 0.05) -> list[VTSpectrum]:
    """Shift every spectrum so that a chosen internal-reference peak sits at
    ``ref_ppm``.  Removes referencing / lock drift between temperatures."""
    out = []
    for s in specs:
        m = np.abs(s.ppm - ref_ppm) <= search_ppm
        if m.sum() < 5:
            out.append(s)
            continue
        pk = s.ppm[m][np.argmax(s.intensity[m])]
        if abs(pk - ref_ppm) < 1e-9:
            # already in place: a shift of a rounding residue (1e-13 ppm on
            # a synthetic file) changes nothing physical but perturbs the
            # arithmetic, and a poorly determined dH! then moves in its
            # second decimal between runs that should be identical
            out.append(s)
            continue
        out.append(VTSpectrum(s.sheet, s.temperature, s.ppm - (pk - ref_ppm),
                              s.intensity))
    return out


def estimate_noise(spec: VTSpectrum, lo_ppm: float, hi_ppm: float) -> float:
    """RMS noise from a signal-free window; used to weight the fit."""
    w = spec.window(lo_ppm, hi_ppm)
    y = w.intensity
    return float(np.std(y - np.poly1d(np.polyfit(w.ppm, y, 1))(w.ppm)))


def _multiplet_lines(n_lines: int):
    """Binomial line offsets (in units of J) and weights for n equal lines."""
    from math import comb
    k = n_lines - 1
    w = np.array([comb(k, i) for i in range(n_lines)], float)
    return np.arange(n_lines) - k / 2.0, w / w.sum()


def _fit_reference_window(spec, lo, hi, sf, n_lines=1):
    """1/T2 of one reference signal in one spectrum.

    ``n_lines`` is the multiplicity: 1 for a singlet, 2 for a doublet, and so
    on.  It matters.  A single Lorentzian fitted to a multiplet does not
    measure its linewidth -- it measures the span of the whole multiplet, or
    latches onto one line and wanders between tabs.  Either way the number is
    wrong and nothing about the fit says so, which is how an unnoticed
    triplet ends up setting the intrinsic linewidth for the whole analysis.

    The line is fitted as a Lorentzian.  Real lines are Voigt, so this runs
    about 12% high on the data it was tested against.  Fitting the Gaussian
    part per tab is not the answer: that split is badly conditioned on a
    single line and the width then wanders further than the bias it removes.
    """
    from scipy.optimize import least_squares

    w = spec.window(lo, hi)
    f = (w.ppm - 0.5 * (lo + hi)) * sf
    y = w.intensity
    off, wt = _multiplet_lines(max(int(n_lines), 1))
    f0 = f[np.argmax(y)]
    span = float(f.max() - f.min())
    hw0 = max(span / 20.0, 0.3)
    # Seed the spacing from the lines that are actually visible.  Started
    # from a generic guess the fit happily collapses the multiplet into one
    # broad line and reports a spacing near zero.
    J0 = span / max(4.0 * len(off), 4.0)
    if len(off) > 1:
        pk, _ = find_peaks_in(spec, lo, hi, sf, min_snr=4.0)
        if len(pk) >= 2:
            gaps = np.diff(sorted(p for p, _ in pk)) * sf
            if gaps.size:
                J0 = float(np.median(gaps))
                f0 = float(np.mean([p for p, _ in pk]) - 0.5 * (lo + hi)) * sf

    singlet = len(off) == 1               # no spacing to fit: J is left out

    def model(q):
        if singlet:
            centre, loghw, amp, c0, c1 = q
            J = 0.0
        else:
            centre, loghw, amp, J, c0, c1 = q
        hw = 10.0 ** loghw
        tot = np.zeros_like(f)
        for o, a_ in zip(off, wt):
            tot += a_ * hw ** 2 / ((f - centre - o * J) ** 2 + hw ** 2)
        return amp * tot + c0 + c1 * f

    p0 = [f0, np.log10(hw0), float(y.max() - np.median(y)), J0,
          float(np.median(y)), 0.0]
    lb = [f.min(), -1.5, -np.inf, 0.0, -np.inf, -np.inf]
    ub = [f.max(), 2.5, np.inf, span, np.inf, np.inf]
    if singlet:
        # J used to be "fixed" by giving it the bounds [0, 1e-9].  That
        # stalls the trust-region solver: it stops at its evaluation limit
        # without converging and returns whatever width it had reached --
        # 80% high on a clean line.  A parameter that is not fitted must not
        # be in the parameter vector at all.
        p0.pop(3); lb.pop(3); ub.pop(3)
    r = least_squares(lambda q: y - model(q), p0, bounds=(lb, ub))
    hwhm = 10.0 ** r.x[1]
    J_fit = 0.0 if singlet else float(r.x[3])
    return float(np.pi * 2.0 * hwhm), J_fit               # R2 = pi * FWHM, J


def measure_reference_r2(specs, lo_ppm, hi_ppm=None, spectrometer_mhz=None,
                         multiplicity=None):
    """Intrinsic 1/T2 at each temperature from one or more reference signals.

    ``lo_ppm`` may be a single window ``(lo, hi)`` given as two arguments, or
    a list of ``(lo, hi)`` windows.  With several references the *shape* of
    the temperature dependence is combined, not the level: different protons
    have genuinely different T2, so only how the width varies with
    temperature transfers.  Each reference is normalised to its own mean and
    the median shape is taken, which discards a reference that misbehaves
    instead of letting it drag the estimate.

    ``multiplicity`` is a pattern (or list of them) for the reference
    signals -- 's', 'd', 't' ... A multiplet fitted as a singlet gives a
    silently wrong linewidth.

    Returns the combined 1/T2 array.  Use :func:`reference_r2_detail` for the
    per-reference values and their disagreement.
    """
    out = reference_r2_detail(specs, lo_ppm, hi_ppm, spectrometer_mhz,
                              multiplicity)
    return out["r2"]


def reference_r2_detail(specs, lo_ppm, hi_ppm=None, spectrometer_mhz=None,
                        multiplicity=None):
    """As :func:`measure_reference_r2`, with the diagnostics kept."""
    from .multiplicity import n_lines as _nlines, parse_multiplicity

    if hi_ppm is not None and np.isscalar(lo_ppm):
        windows = [(float(lo_ppm), float(hi_ppm))]
    else:
        windows = [tuple(float(v) for v in w) for w in lo_ppm]
    sf = spectrometer_mhz
    mults = multiplicity if isinstance(multiplicity, (list, tuple)) \
        else [multiplicity] * len(windows)
    mults = list(mults) + [None] * (len(windows) - len(mults))

    per, js = [], []
    for (lo, hi), m in zip(windows, mults):
        try:
            nl = _nlines(parse_multiplicity(m)) if m else 1
        except ValueError:
            nl = 1
        vals, jj = [], []
        for sp in specs:
            r2, J = _fit_reference_window(sp, lo, hi, sf, nl)
            vals.append(r2); jj.append(J)
        per.append(np.array(vals)); js.append(float(np.median(jj)))
    per = np.array(per)                               # (n_ref, n_T)

    if per.shape[0] == 1:
        return {"r2": per[0], "per_ref": per, "windows": windows,
                "spread": None, "J": js, "correlation": None}

    shapes = per / per.mean(axis=1, keepdims=True)
    med = np.median(shapes, axis=0)
    level = float(np.median(per.mean(axis=1)))
    spread = np.std(shapes, axis=0)
    cors = []
    for i in range(shapes.shape[0]):
        others = np.median(np.delete(shapes, i, axis=0), axis=0)
        if np.std(shapes[i]) > 0 and np.std(others) > 0:
            cors.append(float(np.corrcoef(shapes[i], others)[0, 1]))
        else:
            cors.append(float("nan"))
    return {"r2": med * level, "per_ref": per, "windows": windows,
            "spread": spread, "J": js, "correlation": cors,
            "shapes": shapes}


def detect_multiplet(spec: VTSpectrum, centre_ppm: float,
                     spectrometer_mhz: float, half_width_hz: float = 30.0,
                     rel_height: float = 0.25, tol_hz: float = 1.2,
                     expect_lines: int | None = None, min_snr: float = 6.0):
    """Measure the multiplicity of the signal nearest ``centre_ppm``.

    Returns a dict with ``couplings`` (J values in Hz, ready for a SiteSpec),
    ``peaks`` (sub-peak positions in ppm), ``snr``, and ``reason`` explaining
    an empty result.

    ``expect_lines`` is the line count implied by a multiplicity the user has
    supplied.  Knowing it turns the job from "decide how many lines there are,
    then measure them" into "measure the n strongest lines", which is far more
    robust -- but only down to the point where the lines are still above the
    noise.  Below that the honest answer is that J cannot be measured, so the
    lines must clear ``min_snr`` and sit symmetrically about the clicked
    shift; otherwise this reports nothing rather than a plausible-looking
    number pulled out of the noise.
    """
    half_ppm = half_width_hz / spectrometer_mhz
    w = spec.window(centre_ppm - half_ppm, centre_ppm + half_ppm)
    x, y = w.ppm, w.intensity - float(np.median(w.intensity))
    top = float(y.max())
    noise = float(np.std(np.diff(y)) / np.sqrt(2.0)) if y.size > 2 else 0.0
    snr = top / noise if noise > 0 else float("inf")
    res = {"couplings": [], "peaks": [], "snr": snr, "reason": ""}
    if top <= 0 or x.size < 9:
        res["reason"] = "no signal in the window"
        return res
    if snr < min_snr:
        res["reason"] = (f"signal-to-noise is only {snr:.0f}; J cannot be "
                         "measured reliably -- enter it by hand")
        return res

    # A line must be the tallest point within +/- ~0.8 Hz, not merely higher
    # than its two immediate neighbours: on a broad, noisy hump every ripple
    # clears that lower bar and a coalesced signal reports dozens of "lines".
    step_hz = float(np.median(np.diff(x))) * spectrometer_mhz
    half = max(int(round(0.8 / max(step_hz, 1e-9))), 2)
    thr = max((0.08 if expect_lines else rel_height) * top, min_snr * noise)
    peaks = []
    for i in range(half, y.size - half):
        seg = y[i - half:i + half + 1]
        if y[i] >= thr and y[i] == seg.max() and y[i] > seg[0] and y[i] > seg[-1]:
            if peaks and (x[i] - peaks[-1][0]) * spectrometer_mhz < 0.8:
                if y[i] > peaks[-1][1]:
                    peaks[-1] = (float(x[i]), float(y[i]))
            else:
                peaks.append((float(x[i]), float(y[i])))

    if expect_lines:
        if len(peaks) < expect_lines:
            res["peaks"] = sorted(p[0] for p in peaks)
            res["reason"] = (f"expected {expect_lines} lines but only "
                             f"{len(peaks)} rise above the noise")
            return res
        peaks = sorted(peaks, key=lambda p: -p[1])[:expect_lines]

    pk = sorted(p[0] for p in peaks)
    res["peaks"] = pk
    if len(pk) < 2:
        res["reason"] = "single line"
        return res
    if len(pk) > 9:
        res["reason"] = f"{len(pk)} maxima -- not a first-order multiplet"
        return res

    # a multiplet straddles the shift that was clicked
    off_hz = abs(float(np.mean(pk)) - centre_ppm) * spectrometer_mhz
    span_hz = (pk[-1] - pk[0]) * spectrometer_mhz
    if off_hz > max(0.35 * span_hz, 2.0):
        res["reason"] = (f"the lines found are not centred on the picked "
                         f"shift (off by {off_hz:.1f} Hz)")
        return res

    gaps = np.diff(pk) * spectrometer_mhz
    if gaps.std() > tol_hz:
        res["reason"] = (f"spacings are uneven "
                         f"({', '.join(f'{g:.1f}' for g in gaps)} Hz)")
        return res
    if gaps.mean() <= 0.8:
        res["reason"] = "lines too close to resolve"
        return res
    res["couplings"] = [round(float(gaps.mean()), 2)] * len(gaps)
    return res


def find_peaks_in(spec: VTSpectrum, lo_ppm: float, hi_ppm: float,
                  spectrometer_mhz: float, min_snr: float = 4.5,
                  min_prominence_frac: float = 0.20):
    """Resolved lines inside a window, with the noise level.

    Height alone does not identify a line.  A partly coalesced signal is a
    broad hump whose ripples are tall -- they can sit at 20x the noise -- but
    barely dip between one and the next, and counting them gives half a dozen
    phantom sites.  What separates a resolved line from a ripple is its
    *prominence*: how far the curve must descend before it climbs to anything
    higher.  A line must therefore stand at least ``min_prominence_frac`` of
    its own height, and 4 sigma, above the dip beside it.
    """
    from scipy.signal import find_peaks as _fp

    w = spec.window(lo_ppm, hi_ppm)
    x, y = w.ppm, w.intensity - float(np.median(w.intensity))
    if x.size < 9:
        return [], 0.0
    noise = float(np.std(np.diff(y)) / np.sqrt(2.0))
    if noise <= 0:
        return [], 0.0
    step_hz = abs(float(np.median(np.diff(x)))) * spectrometer_mhz
    dist = max(int(round(0.8 / max(step_hz, 1e-9))), 1)

    idx, props = _fp(y, height=min_snr * noise, distance=dist,
                     prominence=4.0 * noise)
    peaks = []
    for i, prom in zip(idx, props["prominences"]):
        if prom < min_prominence_frac * y[i]:
            continue
        # the maximum lies between samples: a parabola through the three
        # points around the tallest sample puts it there to a fraction of
        # a step (0.2 Hz per step at 400 MHz is a visible error on a J)
        xp, yp = float(x[i]), float(y[i])
        if 0 < i < y.size - 1:
            den = y[i - 1] - 2.0 * y[i] + y[i + 1]
            if den < 0:
                dx = 0.5 * (y[i - 1] - y[i + 1]) / den
                if abs(dx) <= 1.0:
                    xp = float(x[i] + dx * (x[i + 1] - x[i - 1]) / 2.0)
                    yp = float(y[i] - 0.25 * (y[i - 1] - y[i + 1]) * dx)
        peaks.append((xp, yp))
    return peaks, noise


def coupling_hint(specs, lo_ppm: float, hi_ppm: float,
                  spectrometer_mhz: float, min_snr: float = 4.5,
                  max_j_hz: float = 25.0, tol_hz: float = 2.5):
    """Which splittings in this window are couplings rather than site gaps.

    A scalar coupling does not depend on temperature and survives exchange --
    the fast-exchange limit of a doublet is still a doublet.  A separation
    between two exchanging sites collapses as the rate rises.  A variable-
    temperature series therefore distinguishes them, which no single spectrum
    can; without it the only guide is the size of the gap, and that fails
    whenever exchanging signals lie closer together than a typical coupling.

    So a spacing counts as a coupling only if it is present, at the same size,
    both in the slowest-exchanging tab and in the fastest-exchanging one that
    still resolves two lines.
    """
    order = sorted(range(len(specs)), key=lambda i: specs[i].temperature)
    found = {}
    for i in order:
        pk, _ = find_peaks_in(specs[i], lo_ppm, hi_ppm, spectrometer_mhz,
                              min_snr)
        if pk:
            found[i] = sorted(p[0] for p in pk)
    if len(found) < 2:
        return []

    keys = [i for i in order if i in found]
    hot_pos, cold_pos = found[keys[-1]], found[keys[0]]
    # The decisive question is whether the splitting is still there once
    # exchange is fast.  A single line at the hot end means it collapsed, so
    # it was a shift difference; only a coupling is still a doublet there.
    # Comparing sizes alone cannot settle it -- a shift difference that has
    # narrowed by 20% looks exactly like a coupling measured 20% badly on a
    # weak signal.
    if len(hot_pos) < 2 or len(cold_pos) < 2:
        return []
    cold = np.diff(cold_pos) * spectrometer_mhz
    hot = np.diff(hot_pos) * spectrometer_mhz
    out = []
    for g in cold:
        if g > max_j_hz:
            continue                      # too wide to be a 1H coupling
        if np.any(np.abs(hot - g) <= max(tol_hz, 0.25 * g)):
            out.append(round(float(g), 2))
    # collapse near-duplicates (a triplet gives the same J twice)
    uniq = []
    for g in sorted(out):
        if not uniq or abs(g - uniq[-1]) > max(tol_hz, 0.25 * g):
            uniq.append(g)
    return uniq


def ab_pair_hint(sites, spectrometer_mhz: float, max_j_hz: float = 25.0,
                 tol_hz: float = 1.5):
    """Four single lines that are really an AB pair in mutual exchange.

    :func:`coupling_hint` calls a splitting a coupling only if it survives
    exchange, because a passive coupling does.  In MUTUAL exchange -- two
    coupled nuclei that swap places -- the coupling collapses together with
    the exchange, so the hint finds none and every line becomes a site: four
    singlets where there are two doublets.  The pattern is unmistakable on
    the resolved tab, though: two pairs with the same spacing (a 1H coupling,
    not more than ``max_j_hz``), the pairs further apart than that spacing,
    and the inner line of each pair taller than the outer one (roofing).
    Returns ``(two sites as doublets, J)`` or ``None``.
    """
    if len(sites) != 4 or any(s.get("n_lines", 1) != 1 for s in sites):
        return None
    ss = sorted(sites, key=lambda d: d["shift_ppm"])
    pos = np.array([d["shift_ppm"] for d in ss], float)
    h = np.array([d.get("height", 0.0) for d in ss], float)
    sf = float(spectrometer_mhz)
    j1, gap, j2 = np.diff(pos) * sf
    if not (0.8 < j1 <= max_j_hz and 0.8 < j2 <= max_j_hz):
        return None
    if abs(j1 - j2) > max(tol_hz, 0.12 * 0.5 * (j1 + j2)):
        return None
    if gap <= max(j1, j2):
        return None
    if not (h[1] >= 0.97 * h[0] and h[2] >= 0.97 * h[3]):   # roofing, with slack
        return None
    J = round(float(0.5 * (j1 + j2)), 2)
    out = []
    for a, b in ((0, 1), (2, 3)):
        out.append({"shift_ppm": round(float(0.5 * (pos[a] + pos[b])), 4),
                    "couplings": [J], "n_lines": 2,
                    "peaks": [float(pos[a]), float(pos[b])],
                    "height": float(max(h[a], h[b])),
                    "snr": max(ss[a].get("snr", 0), ss[b].get("snr", 0))})
    out.sort(key=lambda d: -d["height"])
    return out, J


def find_sites(spec: VTSpectrum, lo_ppm: float, hi_ppm: float,
               spectrometer_mhz: float, min_snr: float = 4.5,
               max_j_hz: float = 25.0, max_sites: int = 8,
               tol_hz: float = 1.2, couplings: list | None = None):
    """Locate the exchanging signals inside a window, with their multiplicity.

    ``couplings``, from :func:`coupling_hint`, lists the splittings in this
    window that behave like scalar couplings across the series; peaks that
    close are treated as one multiplet and anything else separates two sites.
    Without it the only guide is the size of the gap (``max_j_hz``), which
    goes wrong whenever exchanging signals lie closer together than a typical
    coupling -- as they often do.

    The threshold here is lower than the one used to *measure* a coupling:
    locating a peak at 5 sigma is reliable, resolving its 7 Hz splitting is
    not, so a weak signal is reported as a site with no coupling rather than
    not reported at all.

    Returns a list of dicts: ``shift_ppm`` (multiplet centre), ``couplings``,
    ``n_lines`` and ``peaks``.
    """
    peaks, noise = find_peaks_in(spec, lo_ppm, hi_ppm, spectrometer_mhz,
                                 min_snr)
    if not peaks or noise <= 0:
        return []

    if couplings:
        def one_multiplet(gap_hz):
            return any(abs(gap_hz - j) <= max(tol_hz, 0.10 * j)
                       for j in couplings)
    elif couplings is not None:
        def one_multiplet(gap_hz):      # measured: nothing survives collapse
            return False
    else:
        def one_multiplet(gap_hz):      # no series information available
            return gap_hz <= max_j_hz

    groups, cur = [], [peaks[0]]
    for prev, p in zip(peaks, peaks[1:]):
        if one_multiplet((p[0] - prev[0]) * spectrometer_mhz):
            cur.append(p)
        else:
            groups.append(cur); cur = [p]
    groups.append(cur)

    out = []
    for g in groups:
        pos = [p[0] for p in g]
        if len(pos) == 1:
            out.append({"shift_ppm": round(pos[0], 4), "couplings": [],
                        "n_lines": 1, "peaks": pos, "height": g[0][1],
                        "snr": round(g[0][1] / noise, 1)})
            continue
        gaps = np.diff(pos) * spectrometer_mhz
        centre = round(float(np.mean(pos)), 4)
        if gaps.std() <= tol_hz and gaps.mean() > 0.8 and len(pos) <= 9:
            J = round(float(gaps.mean()), 2)
            out.append({"shift_ppm": centre, "couplings": [J] * len(gaps),
                        "n_lines": len(pos), "peaks": pos,
                        "height": max(p[1] for p in g),
                        "snr": round(max(p[1] for p in g) / noise, 1)})
        else:
            # unevenly spaced: report the centre but claim no coupling
            out.append({"shift_ppm": centre, "couplings": [],
                        "n_lines": len(pos), "peaks": pos,
                        "height": max(p[1] for p in g),
                        "snr": round(max(p[1] for p in g) / noise, 1)})

    out.sort(key=lambda d: -d["height"])
    return out[:max_sites]
