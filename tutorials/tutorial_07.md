# Tutorial 7 — Defending the numbers

A fit always returns numbers. This tutorial is about knowing which of them to
quote, with which uncertainty, and how to answer the questions a referee will
ask: what the thermocouple error does, what the Eyring line is, what happens
if one point is left out, and what the best-determined temperature means.
The data are the two conformers of [tutorial 3](tutorial_03.html), fitted
here as two separate regions.

**Files**: [tutorial_07.xlsx](tutorial_07.xlsx), [tutorial_07.json](tutorial_07.json).
True values: ΔH‡ = 15.50 kcal/mol, ΔS‡ = 1.00 cal/mol/K,
ΔG‡(298.15 K) = 15.20 kcal/mol.

Open the JSON, press *Fit all regions*, and go to the *singlets 4.2-3.6* tab.

<figure>
<img src="img/t07_01_results.png" alt="The results card of the singlets region">
<figcaption>The singlets: ΔH‡ = 15.46 ± 0.03 kcal/mol, ΔS‡ = 0.86 ± 0.10 cal/mol/K, ΔG‡(298 K) = 15.20 ± 0.002, formal errors; combined ±0.37, ±1.10, ±0.06.</figcaption>
</figure>

## 1. Quote the combined row, not the boxes

The boxes carry the formal error of the fit, which is what the covariance
matrix says when the model is exactly right and the only noise is the one in
the baseline. On real data that is never the whole story. The error budget
adds what the fit cannot know: the scatter of the per-temperature rates
about the line, the thermocouple, the assumed intrinsic linewidth. The
*combined (quadrature)* row is the number to quote, and it is the number the
saved figures and the text report quote. Here ±0.03 becomes ±0.37 kcal/mol on
ΔH‡.

## 2. The thermocouple

Under **1 Data**, change the thermocouple uncertainty from 0.5 K random and
1.0 K systematic to 0.2 K random and 2 K systematic, as for a probe that has
not been calibrated. The budget follows at once, without refitting:

<figure>
<img src="img/t07_02_results_thermo.png" alt="The same results card with the thermocouple inputs at 0.2 K random and 2 K systematic">
<figcaption>With ±2 K systematic the temperature row grows from 0.14 to 0.21 kcal/mol on ΔH‡ and from 0.05 to 0.11 on ΔG‡(298 K): a systematic offset of the whole temperature scale moves ΔG‡ almost one to one through T·ΔS‡.</figcaption>
</figure>

A systematic offset leaves the shape of the Eyring line alone and shifts its
temperature axis; the random part scatters the points. Calibrate the probe
(methanol or ethylene glycol) and put honest numbers here: they go straight
into the uncertainty you publish. Put them back to 0.5 and 1.0 before going
on.

## 3. Which line

Above the Eyring plot, three buttons choose what the line and the boxes
describe.

<div class="figrow">
<figure>
<img src="img/t07_03_eyring_global.png" alt="The Eyring plot with the line of the lineshape fit">
<figcaption><em>lineshape fit</em>: ΔH‡ and ΔS‡ fitted to every spectrum at once; the points are the rates fitted temperature by temperature and are not used for the line. This is the result.</figcaption>
</figure>
<figure>
<img src="img/t07_05_eyring_unweighted.png" alt="The Eyring plot with the unweighted regression through the points">
<figcaption><em>unweighted</em>: ordinary least squares through the points. ΔH‡ = 15.27 ± 0.08, ΔS‡ = 0.27 ± 0.28, ΔG‡(298 K) = 15.19: the cross-check the text report prints.</figcaption>
</figure>
<figure>
<img src="img/t07_06_eyring_weighted.png" alt="The Eyring plot with the weighted regression">
<figcaption><em>weighted</em>: 1/σ² from each point's formal error. The line follows the most precise points, near coalescence.</figcaption>
</figure>
</div>

<figure>
<img src="img/t07_04_results_unweighted.png" alt="The results card with the unweighted line chosen">
<figcaption>With a regression chosen, the boxes, the R² and the first row of the budget describe that line, and the saved figures draw it.</figcaption>
</figure>

The global lineshape fit is the method: it uses every point of every
spectrum, weighted by the noise, and it is the only one of the three that
does not depend on how well a rate can be extracted from each spectrum
alone. The regressions are there to show that the rates, taken one by one,
tell the same story; when they do not, the text report's χ² ratio and the
*scatter* row say so. Go back to *lineshape fit*.

## 4. Leaving a point out

Double-click a point on the Eyring plot to kill it; double-click again to
revive it. Here the coldest point (260 K) is killed:

<div class="figrow">
<figure>
<img src="img/t07_07_eyring_killed.png" alt="The Eyring plot with the 260 K point killed, drawn as an open circle">
<figcaption>A killed point stays on the plot as an open circle and leaves the line.</figcaption>
</figure>
<figure>
<img src="img/t07_08_results_killed.png" alt="The results card after killing a point: the regression over the survivors, with a note">
<figcaption>The boxes switch to the regression over the nine surviving points (ΔH‡ = 15.40 ± 0.07, ΔG‡(298 K) = 15.19) and a note says why: the lineshape fit included the killed spectrum and no longer applies.</figcaption>
</figure>
</div>

Killing a point is a decision about the data, so it is never silent. The
rate table marks the temperature, the budget's first row says *unweighted
line*, save writes the figures as shown, and *Fit all regions* rebuilds the
lineshape fit without that spectrum. A point excluded by the program
because its rate is not identifiable (deep in slow or fast exchange) is
different: it is struck through in the rate table, not drawn, and can be
forced back in from there. Revive the point before going on.

## 5. The best-determined temperature

Open the *full text report* tab.

<figure>
<img src="img/t07_09_report.png" alt="The text report of the singlets region">
<figcaption>The report: the rate at every temperature with its error and ΔG‡(T), the activation parameters with their correlation, the best-determined temperature, the regression cross-check and the χ² ratio, then the sensitivity tests.</figcaption>
</figure>

ΔH‡ and ΔS‡ are 0.998 correlated: the Eyring intercept is an extrapolation
to 1/T = 0, so the data fix the line only where they are, and a slightly
steeper line with a slightly higher intercept fits almost as well. ΔG‡ at a
temperature inside the measured range is what the data fix. The report
marks the temperature where its uncertainty is smallest, 293 K here,
ΔG‡ = 15.21 ± 0.002 kcal/mol against ±0.002 at 298 K, which is also inside
the range; for the DMF series of tutorial 1, measured between 350 and 440 K,
298 K is an extrapolation and the report says so. Quote ΔG‡ at the
best-determined temperature, or at 298 K if it is inside the range; quote
ΔH‡ and ΔS‡ together with their combined uncertainties, or not at all. A ΔS‡
that looks mechanistically interesting is often the ΔH‡ error in disguise.

The two checks on the model itself are in the same report: the residual of
every spectrum against its noise (about 1 for a fit that describes the
data; above 3 the model is wrong, usually a multiplet treated as a singlet
or a stray peak in the window), and the χ² of the global fit against that of
the independent per-temperature fits (1.001 here; a warning appears above
1.2, when the rates do not want to lie on one Eyring line).

## 6. A second signal of the same process

<figure>
<img src="img/t07_10_doublets_results.png" alt="The results card of the doublets region">
<figcaption>The doublets, 2.8 ppm away and coalescing 22 K lower: ΔH‡ = 15.43 ± 0.02, ΔS‡ = 0.78 ± 0.06, ΔG‡(298 K) = 15.20; combined ±0.45, ±1.41, ±0.06.</figcaption>
</figure>

Two regions that agree within their combined uncertainties are the best
defence of a lineshape analysis, because they share nothing but the rate
constant. Link them ([tutorial 3](tutorial_03.html)) to get one result from
all the spectra, with the disagreement between the regions as a row of the
budget.

## What to write in the paper

For this data set: ΔG‡(293 K) = 15.21 ± 0.06 kcal/mol; ΔH‡ = 15.5 ± 0.4
kcal/mol and ΔS‡ = 0.9 ± 1.1 cal/mol/K (combined uncertainties: fit
statistics, scatter of the rates, ±1 K systematic and ±0.5 K random in the
temperature, ±10 % in the intrinsic linewidth taken from the TMS line); from
a global lineshape fit of ten spectra between 260 and 350 K. The saved
`summary.txt` has every number in this sentence.
