# Coalescent — methods and rationale

What the program does, and why it does it that way. The user-facing
description is in [MANUAL.md](MANUAL.md).

## The analysis, step by step

1. **Read and preprocess.** Every spectrum is parsed, its temperature taken
   from the tab or file name, the spectra optionally aligned on an internal
   reference (command line) or by manual offsets (graphical interface),
   baseline-corrected if asked, and normalised. Noise is measured in a
   signal-free window and weights the fit.
2. **One rate constant per temperature.** A coarse grid scan over log k,
   followed by Levenberg–Marquardt refinement, then a second pass: the first
   scan ran with the *initial* chemical shifts, so once the shared parameters
   are optimised k is rescanned on a finer grid at every temperature and
   refined again. Without that a single temperature can be left in a local
   minimum, showing up as one point far off the Eyring line. Where the
   shifts are allowed to drift with temperature the stage is fitted once
   more from a start in which the drift is held, then released, because a
   free drift can absorb a wrong k; that second fit replaces the first only
   if it ends at a lower χ². It is given up as soon as, at its present pace,
   it could not get below the first fit with all the iterations it has left
   (checked every 20 iterations, twice in a row); a second fit that is
   already below the first is never interrupted. Amplitude,
   zero-order phase and the polynomial baseline are not nonlinear parameters:
   they are eliminated exactly at every step by variable projection (the
   design matrix carries absorption and dispersion components plus baseline
   polynomials, solved by linear least squares). Only k, 1/T₂ and the shifts
   are searched over, which is why the fit converges reliably. One Gaussian
   width for the series turns the Lorentzians into Voigt profiles, which is
   what shimming does to real lines.
3. **Referencing drift.** In VT work the lock moves with temperature, and a
   drift of a fraction of a linewidth wrecks the fit of the sharpest
   slow-exchange spectra while looking perfect by eye. If the spectra were
   aligned beforehand, that is the end of it. Otherwise a rigid shift of the
   whole region is fitted for each temperature. Exchange never translates a
   multiplet bodily, so this cannot absorb kinetics. Once the lines have
   merged, a single line's position cannot tell an offset from the
   populations, so the offset is pinned at zero there. The constant and
   linear-in-T parts of the offsets are pure gauge (the site shifts and their
   temperature dependence already describe them) and are projected out of the
   covariance.
4. **Goodness of fit.** The residual is compared with the noise measured from
   the residual's own point-to-point scatter, std(diff(r))/√2: noise is
   uncorrelated between adjacent points while model error is smooth, so this
   works even when the fit is bad and needs no blank region. A fit that
   describes the data gives rmse/noise ≈ 1. Above about 3 the *model* is
   wrong, not the rate, and the report says so. The usual cause is unmodelled
   multiplicity: fitting a doublet as a singlet leaves the rate looking
   plausible while ΔH‡ comes out at about half its true value.
5. **Which temperatures carry a rate.** Two questions are asked of every
   spectrum. Is k precise from this spectrum alone? And is k precise given
   what is known: 1/T₂ varies smoothly with temperature, because relaxation
   is set by tumbling and field homogeneity. Deep in fast exchange the
   exchange term is most of the width, so a spectrum admitted on the strength
   of the smoothness prior still clears a second test: holding 1/T₂ smooth
   must not make it fit worse than the spectra that need no help. Temperatures
   that fail are reported but excluded from the Eyring analysis; the analysis
   needs at least four. A spectrum with no signal in the window (below 5 % of
   the others) is set aside, and so is one the model cannot describe at all
   (residual more than twenty times the others'). A spectrum killed by hand
   in the graphical interface is treated differently from all of these: it
   is taken out before anything is fitted, so the analysis is exactly that
   of the same data without it. The spectra share their chemical shifts,
   the drift of those shifts, the Gaussian width and the smoothness of
   1/T₂, and a killed spectrum left in the per-temperature stage would still
   act on the others through them. It is fitted afterwards on its own, with
   the shared quantities held and its 1/T₂ tied to that of its retained
   neighbours, only so that its rate can be displayed.
6. **Rescue from the trend.** Near coalescence the per-temperature fit has
   two minima, the true rate and a fully averaged line with 1/T₂ bent to
   reproduce the width. A temperature that landed in the wrong one is seeded
   from the Eyring trend of its neighbours and refitted alone; the result is
   kept only if that spectrum fits as well or better.
7. **Outliers.** Any retained point far off the Eyring line is judged against
   a Theil–Sen line with a median-absolute-deviation scale, so neither the
   line nor the spread can be dragged around by the point being judged, and
   against its own error bar. A point a factor of ten or more off the line is
   excluded automatically and reported; one between 1.3 and 10 off is flagged
   and left in, because that is the experimenter's call: a bad spectrum, a
   mis-recorded temperature, or a real change of mechanism.
8. **Eyring.** A regression of ln(k/T) against 1/T, then a *global* refit of
   every spectrum simultaneously with ΔH‡ and ΔS‡ as the shared parameters.
   The global fit is the quoted result; the regression is printed as a
   cross-check, and the χ² of the global fit is compared with that of the
   independent per-temperature fits. If the global fit describes the spectra
   markedly worse (more than 20 %), the rates do not lie on one Eyring line
   under the current assumptions — most often the intrinsic linewidth imposed
   from a reference peak — and the report warns.
9. **Van 't Hoff**, whenever the populations are fitted. Stage 2 fits
   ln K = ln(p_j/p_0) at each temperature, and the global fit ties the
   populations together with shared ΔH° and ΔS°, exactly parallel to the rate
   treatment. Fast-exchange spectra carry no rate but place the averaged line
   at the population-weighted mean shift, so they are kept for the
   populations. The reverse barrier follows from detailed balance.
10. **Uncertainty.** The error budget has one row per source: the covariance
    of the fit; the scatter of the per-temperature rates (or ln K values)
    about the line, from a regression with a systematic floor on the errors
    that absorbs what the formal errors miss; the thermocouple errors, random
    and systematic, propagated to first order through the unweighted line (a
    common offset moves every point together, the random part each point on
    its own); the sensitivity to the assumed 1/T₂, when it is imposed from a
    reference; and, for a link group, the disagreement between its regions.
    The quadrature sum is the number to quote, and it is the number the
    figures and the text report quote: the page, the saved figures and
    `summary.txt` are computed by the same recipe, to the last digit. On real
    data the formal fit error is usually the smallest term by an order of
    magnitude.

## Three lineshape engines

- **classical** (Kubo–Sack, `coalescent/lineshape.py`): any number of sites, any
  populations, any exchange topology obeying detailed balance, and multiplets
  arising from coupling to *passive* partners whose spin states survive the
  jump, in the first-order limit. Exact for the usual case of separate signals
  exchanging, such as the two N-methyl singlets of an amide.
- **mutual** (density matrix in Liouville space, `coalescent/liouville.py`): the
  sites are the nuclei of one coupled spin system and the event permutes them
  — ring inversion swapping the two protons of a CH₂, any AB ⇌ BA. The full
  spin Hamiltonian is diagonalised, so strong coupling is exact, and the J
  between the sites stops being observable once exchange is fast, which a
  passive-J model cannot reproduce: it keeps the splitting at infinite rate
  and the barrier comes out wrong. Populations are equal by symmetry. The J
  entered is a starting value: the splitting read off a spectrum is already a
  few tenths of a hertz below J once exchange broadens the lines.
- **conformers** (density matrix, two configurations): the same coupled
  nuclei at their own shifts, with their own J, in each of two conformers,
  the event moving the molecule between them without swapping nuclei.
  Populations belong to the conformers, so K, ΔH° and ΔS° describe conformer
  1 → 2. In the first-order limit this equals the classical engine with a
  passive partner; it matters when Δν is only a few J in one of the
  conformers, such as a diastereotopic CH₂ 0.05 ppm apart at 400 MHz.

The block-factorised Liouville engine is checked against an independent full
Kronecker build in `tests/validate_liouville.py`.

## The intrinsic linewidth, 1/T₂

Exchange broadening and intrinsic linewidth are the same observable: whatever
width the model is not allowed to call intrinsic it must call exchange. In
slow exchange the observed width is (1/T₂ + k)/π, so an error in 1/T₂ is
subtracted straight from k; where the exchange broadening is small, a few per
cent on 1/T₂ is tens of per cent on k. Past coalescence the same error barely
registers. So an error in 1/T₂ does not shift the Eyring line, it *tilts* it,
which is to say it biases ΔH‡. Every fit in a reference mode therefore reports
how far ΔH‡, ΔS‡ and ΔG‡ move for a systematic error in 1/T₂ (±10 %, or the
measured disagreement between several references), and by what factor each
temperature's k changes.

The four modes:

- `reference` / `reference_scaled`: 1/T₂ pinned to the linewidth of a
  non-exchanging peak measured at each temperature, exactly or times one
  fitted factor. Best when the reference relaxes like the signals being
  fitted. It is a strong constraint: if the reference is intrinsically
  narrower than the signals, `reference` forces the difference to be
  explained as exchange and k comes out too large; `reference_scaled` absorbs
  a constant ratio.
- `per_temperature`: one free 1/T₂ per spectrum; the reference is not used.
  In slow exchange k and 1/T₂ are degenerate and those spectra are dropped as
  unidentifiable. On real data whose shimming varies between spectra this is
  often the only honest choice, and the spectra dropped carried no rate
  information anyway.
- `global`: one 1/T₂ for the series.

**Reference peaks.** The reference is fitted as a Lorentzian (with a linear
baseline); real lines are Voigt, so it runs about 12 % high, and fitting a
Gaussian part per spectrum is worse, because that split is badly conditioned
on a single line. **Give the multiplicity if the reference is not a singlet.**
A multiplet fitted as a single Lorentzian reports the span of the multiplet,
or latches onto one line and wanders between spectra, and nothing about the
fit says so. With two or more references the *shape* of the temperature
dependence is combined, not the level: different protons have genuinely
different T₂, so only how the width varies with temperature transfers. Each
reference is normalised to its own mean and the median shape taken, which
discards a misbehaving reference rather than letting it drag the estimate;
their disagreement is then a measured uncertainty on 1/T₂. Choosing between
references by which gives the best fit would be selection on the data being
fitted and is not offered.

## Baselines, and why flattening first is a trap

Each region fits its own polynomial baseline over its own window, at each
temperature, solved exactly by variable projection. Correcting the baseline
beforehand adds no capability, and on real data it makes things markedly
worse. Measured across twelve windows on a real series:

| baseline treatment | ΔH‡ spread (kcal/mol) | ΔG‡ spread |
|---|---|---|
| fitted linear, per window (default) | 0.38 | 0.005 |
| fitted constant only | 1.16 | 0.019 |
| fitted cubic | 5.21 | 0.136 |
| asymmetric least squares beforehand, then linear | 8.91 | 0.219 |

The window dependence is not really a baseline problem. A Lorentzian's tails
decay slowly, so over a finite window they look like a gently sloping
background: tails and baseline are partly degenerate. Whatever freedom the
baseline is given it takes from the tails, and the tails set the linewidth,
which sets k. Asymmetric least squares is the extreme case: it treats broad
features as background, and a signal near coalescence *is* a broad hump. Keep
the baseline order at 1 and leave the pre-correction off unless the baseline
genuinely rolls.

## Windows

Where a region's edges go is a human choice, and the program deliberately has
no window optimiser. Widening a window adds flat baseline, which the model
reproduces exactly, so any residual-based score improves the wider you go
regardless of the peaks. And choosing the best-fitting window and then quoting
that fit's error bars is selection on the data being fitted: it biases the
parameters and shrinks the error bars while looking like an improvement. What
the choice costs is a systematic uncertainty, and it is worth measuring by
hand: on a real series ΔG‡ moved by 0.014 kcal/mol across twelve windows while
ΔH‡ moved by 0.62, ten times the statistical error on ΔH‡ from any one of
them. *Auto window* takes the arbitrariness out of the edges by deriving each
spectrum's window from the signals themselves plus a stated margin.

## Rate-constant convention

Getting this wrong shifts ΔG‡ by RT ln 2 ≈ 1.7 kJ/mol. The reported k is the
pseudo-first-order rate constant for the **forward step of the reference
pair**, k(A→B) = X[B,A], with the reference pair defaulting to sites 0 and 1.
For two equally populated sites this is the usual site-exchange rate constant,
for which coalescence occurs at k = πΔν/√2 and the slow-exchange excess
linewidth is k/π. For uneven populations the reverse rate k(B→A) = k·p_A/p_B
is generated automatically and the activation parameters returned are those
of the A→B direction. More than two sites, or a non-random topology, is set
with an exchange template of relative rates; reverse rates follow from
detailed balance, so the result stays thermodynamically consistent whatever
the populations.

## Ground-state thermodynamics

With populations fitted (`thermo`), the same spectra give the equilibrium as
well as the barrier, because the populations are in the lineshape:

    K = p_j / p_0 = exp(−ΔG°/RT),   ln K = ΔS°/R − ΔH°/(RT)

ΔH°, ΔS°, ΔG° and their covariance are reported for every minor site relative
to site 0. Because ln(p_j/p_0) is itself a fitted parameter, its variance is
read straight off the covariance matrix. The sign convention matches the
rates, site 0 → site j, so the reverse barrier is fixed exactly by detailed
balance:

    ΔH‡(B→A) = ΔH‡(A→B) − ΔH°     ΔS‡(B→A) = ΔS‡(A→B) − ΔS°

propagated with the full joint covariance, including the cross-covariance
between activation and ground-state parameters. In practice ΔH° and ΔS° come
out considerably better determined than ΔH‡ and ΔS‡: the populations are
visible at every temperature, including the slow-exchange ones that carry no
rate information.

## Multiplets

Each site takes a multiplicity and its J values, deliberately split: the
number of lines is discrete, hard to count on a noisy or partly coalesced
signal, and usually known; J is continuous and easy to measure once the number
of lines is known. Left blank, both are worked out from the spectra by a vote
across temperatures. A scalar coupling does not depend on temperature and
survives exchange (the fast-exchange limit of a doublet is still a doublet),
while a shift difference collapses, so a splitting counts as a coupling only if
it is still there, at the same size, in the fastest-exchanging spectrum. Judging
by the size of a gap would fail whenever exchanging signals lie closer than a
typical J. The evidence is weighed asymmetrically: a resolved, evenly spaced
splitting outranks "one line" seen at many temperatures, because exchange can
collapse a doublet into one line but never split a singlet. A signal too weak
to show its splitting is reported with no coupling rather than not at all; a
pattern that does not match what is seen is reported rather than fitted.

What it costs to get this wrong, on the doublets of `Conformers_VT.xlsx`:

| | ΔH‡ (kcal/mol) | ΔG‡(298) | worst residual / noise |
|---|---|---|---|
| J left blank | 7.78 | 14.99 | 29 |
| J = 6.8 Hz | 15.44 | 15.20 | 1.0 |
| true | 15.50 | 15.20 | |

ΔH‡ out by a factor of two while ΔG‡ still looks reasonable, which is what
makes it dangerous; the goodness-of-fit check refuses to let a misfit of that
size pass unremarked.

## How accurately the sites have to be picked

Not very. The shifts are starting values and the fit refines them and their
temperature dependence. On the DMF example, whose two singlets are 36 Hz apart:

| starting shifts wrong by | result |
|---|---|
| up to ±8 Hz, either or both peaks | identical to picking them exactly |
| A and B swapped | identical (they are labels) |
| 12–16 Hz too close together | ΔG‡ within 0.06 kcal/mol; ΔH‡ drifts by ~0.7 |
| 32 Hz too far apart | ΔG‡ fine; the window no longer suits the peaks and 4 of 10 temperatures are discarded |
| both on the same peak | fails: ΔG‡ out by 3.7 kcal/mol |

The one thing that breaks the fit is starting two sites in the same place,
because nothing then distinguishes them; the program refuses to run if two
sites start within 2 Hz of each other. The practical rule: pick the sites on
the coldest spectrum, where the peaks are sharp and separate.

## Reading the output

ΔH‡ and ΔS‡ from DNMR are almost always about 0.99 correlated: the Eyring
intercept sits at 1/T = 0, hundreds of kelvin outside the data, so slope and
intercept trade off against each other. An R² of 0.9999 on the ln(k/T) line
and a correlation of +0.998 are perfectly compatible: the first says the line
goes through the points, the second that ΔH‡ and ΔS‡ are not separately
determined. Both errors are real; they are just not independent. Hence:
quote ΔG‡ at the best-determined temperature (the minimum-variance point,
usually near the middle of the range), quote ΔH‡ and ΔS‡ together with their
covariance or not at all, and treat a mechanistically interesting ΔS‡ with
suspicion. The report warns when the data do not bracket coalescence, when
the temperature range is under 40 K, and when 298 K is an extrapolation.

## Systematic errors the fit cannot see

These usually dominate, so the numbers are only as good as the experiment:
the intrinsic linewidth (above); temperature calibration, where an
uncalibrated probe is easily 2–3 K off and a systematic offset goes straight
into ΔS‡ — calibrate with methanol or ethylene glycol and set the thermocouple
errors honestly, the error budget tells you what they cost; the extrapolated
slow-exchange shift separation, if the coldest spectrum is not fully frozen
out (`fit_dshift_dT` extrapolates linearly, an assumption, not a measurement);
referencing and shimming drift between spectra; and an unresolved coupling or
overlapping impurity inside the window, which shows up as structured
residuals.

## Validation

`tests/validate.py` checks the classical engine against everything that can
be checked analytically or by an independent route: integral conservation at
every rate; slow-exchange linewidth (1/T₂ + k)/π and peak positions;
fast-exchange collapse to the population-weighted mean; coalescence exactly at
k = πΔν/√2; detailed balance and the k convention for 2, 3 and 4 uneven sites;
exact recovery of ΔH°/ΔS° by the van 't Hoff regression; the reverse barrier
reproducing k(B→A) = k(A→B)·p_A/p_B to 1e-14 and ΔG‡(B→A) − ΔG‡(A→B) = −ΔG°
at every temperature; the frequency-domain result against an independent
time-domain propagation (matrix-exponential FID and Fourier transform, ~1e-9);
and multiplet bookkeeping against an explicitly expanded site set (~1e-16).
`tests/validate_liouville.py` checks the density-matrix engine against the
classical one in the uncoupled limit, the closed-form AB quartet, the
fast-exchange limit, a full Kronecker build, detailed balance and
normalisation. `tests/test_mutual_roundtrip.py` shows the classical engine
failing on an AB pair in mutual exchange, with or without a passive J, and the
mutual engine agreeing with the singlet control. The end-to-end recovery of
known activation and ground-state parameters from synthetic workbooks is in
[examples/BENCHMARKS.md](examples/BENCHMARKS.md), regenerated by
`python examples/run_examples.py`. `tests/check_page_vs_files.py` drives the
page itself (headless Chrome) through the examples and compares every number
it shows -- the boxes, every row of every error budget, for each choice of
Eyring line, after the thermocouple inputs change and with points killed --
with the results files that save writes, and the page's save with the
command line's; the two paths share one recipe and must agree to the last
digit shown. `tests/test_kill_equals_remove.py` analyses the tutorial data
twice, once with some spectra killed and once with those spectra taken out
of the data, and requires every result for the retained spectra to be
identical, not merely close. `tests/test_second_start_watch.py` checks the
rule that gives up a hopeless second start of the tab-by-tab stage.
