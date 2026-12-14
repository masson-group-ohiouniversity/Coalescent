# Tutorial 2 — Preprocessing and the intrinsic linewidth

The same ten DMF spectra as [tutorial 1](tutorial_01.html), set up naively
this time: no alignment, no reference peak, no noise window, the intrinsic
linewidth left free. You will fit that, then add the preprocessing choices one
at a time and watch what each does to the numbers and to the error budget.
The point is not that the naive fit is bad — it is not — but that each choice
answers a definite question, and that the uncertainty you quote depends on
which questions you let the data answer.

**Files**: [tutorial_02.xlsx](tutorial_02.xlsx) (identical to tutorial 1's
workbook), [tutorial_02.json](tutorial_02.json) (the naive set-up). True
values: ΔH‡ = 20.79 kcal/mol, ΔS‡ = 0.48 cal/mol/K, ΔG‡(298.15 K) =
20.65 kcal/mol.

## A. The naive set-up

Open `tutorial_02.json` and look at the two panels before fitting.

<div class="figrow">
<figure>
<img src="img/t02_01_preprocessing_naive.png" alt="The Preprocessing step with nothing set but the normalisation">
<figcaption>Normalisation only. No offsets, no reference peak, no noise window: the fit will weight every spectrum equally.</figcaption>
</figure>
<figure>
<img src="img/t02_02_region_naive.png" alt="The region card with 1/T2 per_temperature and the rigid shift per spectrum on">
<figcaption>The region: 1/T₂ <em>per_temperature</em> (a free linewidth at every temperature) and <em>rigid shift per spectrum</em> ticked, since nothing else takes the referencing drift out.</figcaption>
</figure>
</div>

Press *Fit all regions*.

<figure>
<img src="img/t02_03_results_naive.png" alt="Results of the naive fit">
<figcaption>Naive: ΔH‡ = 20.98 ± 0.13 kcal/mol, ΔS‡ = 0.93 ± 0.33 cal/mol/K, ΔG‡(298 K) = 20.70 ± 0.04; combined ±0.22, ±0.49, ±0.08. Three rows in the budget: there is no 1/T₂ assumption to test, because 1/T₂ was fitted.</figcaption>
</figure>

<figure>
<img src="img/t02_04_panels_naive.png" alt="Fits at each temperature for the naive set-up">
<figcaption>The fits are fine at every temperature: with a free linewidth and a free shift per spectrum the model can follow the data. The question is what the freedom costs.</figcaption>
</figure>

The result is 0.2 kcal/mol high on ΔH‡ and a little high on ΔG‡, inside its
combined uncertainty — and that uncertainty is *smaller* than tutorial 1's
±0.67. This is the first lesson: a budget with fewer rows is not a better
result. With 1/T₂ free at each temperature the fit decides, spectrum by
spectrum, how much of the width is exchange and how much is intrinsic; where
exchange is slow the two are nearly interchangeable, and the formal error
(±0.13 here) is what the fit reports for *that* ambiguity, not for the
systematic error a wrong linewidth would make.

## B. A signal-free window: weights

Under **2 Preprocessing**, *Signal-free window → noise weighting*, type 5.5
and 7 (or press *drag* and drag across empty baseline in the stack). Refit.

<figure>
<img src="img/t02_05_results_noise.png" alt="Results with the noise window set">
<figcaption>With weights: ΔH‡ = 20.72 ± 0.13, ΔS‡ = 0.30 ± 0.31, ΔG‡(298 K) = 20.63 ± 0.03; combined ±0.22, ±0.50, ±0.08.</figcaption>
</figure>

The noise measured in that window weights each spectrum by 1/σ², so a noisy
spectrum counts for less than a clean one, and it gives the residual-to-noise
figure the report uses to judge each fit (about 1 when the model describes
the data). The numbers move within their errors; the budget hardly changes.
On synthetic data of uniform noise this choice does little; on a real series
where the hot spectra were run with fewer scans it matters, and without a
window the misfit warnings cannot be given at all.

## C. A reference peak: the intrinsic linewidth

Under *Non-exchanging peaks → pin 1/T₂*, press *+ add a reference peak* and
enter 7.88 and 8.02 (the formyl CH). In the region card set 1/T₂ to
*reference_scaled*. Refit.

<figure>
<img src="img/t02_06_preprocessing_reference.png" alt="The Preprocessing step with the reference peak and the noise window set">
<figcaption>The reference peak's width at every temperature is reported under the window, as a full width at half maximum in Hz.</figcaption>
</figure>

<figure>
<img src="img/t02_07_results_reference.png" alt="Results with the reference peak">
<figcaption>With the reference: ΔH‡ = 20.75 ± 0.03, ΔS‡ = 0.36 ± 0.07, ΔG‡(298 K) = 20.64 ± 0.01; and a fourth row, the 1/T₂ assumption, which now dominates the combined uncertainty.</figcaption>
</figure>

Two things happened. The formal errors dropped four- to five-fold, because
the linewidth is no longer a free parameter competing with the rate at the
cold end. And the budget gained a row, the sensitivity of the result to a
10 % error in the imposed linewidth, which is large: a tenth of the
intrinsic width is a good part of the exchange broadening at 350 K, and an
error there tilts the Eyring line. Both are true at once. The reference
makes the fit sharper and makes the assumption explicit; the combined
uncertainty is the honest one.

*reference_scaled* multiplies the reference width by one factor fitted for
the whole series, in case the exchanging protons relax differently from the
reference proton. *reference* imposes the width as is; *global* fits one
linewidth for the whole series and uses no reference; *per_temperature* is
the naive choice above. Which to use: a reference whenever the molecule
offers a sharp non-exchanging line (a solvent residual, TMS, a remote
methyl), scaled unless you have a reason to trust the width exactly.

## D. Alignment: referencing drift

Under *Manual alignment*, align each spectrum on the formyl CH, or let the
configuration do it: this is the set-up of tutorial 1 (`align_ppm` 7.95).
In the region card, *rigid shift per spectrum* goes off, since the drift is
now taken out before the fit. Refit.

<figure>
<img src="img/t02_08_results_aligned.png" alt="Results with alignment, identical to tutorial 1">
<figcaption>Aligned: ΔH‡ = 20.74 ± 0.03, ΔS‡ = 0.36 ± 0.07, ΔG‡(298 K) = 20.64 ± 0.01; combined ±0.67, ±1.60, ±0.19. Tutorial 1's numbers.</figcaption>
</figure>

Nothing changed, within rounding: the rigid shift per spectrum in the fit and
the alignment before it remove the same drift. Why do it, then? Because the
fitted shift costs a parameter per spectrum, and at the temperatures where
the lines have merged into one broad hump that parameter is poorly
determined and can trade against the rate. Aligning on a peak that does not
exchange takes the drift out with no cost to the fit. Use the alignment when
there is such a peak; leave the rigid shift on when there is not.

## E. The reference width imposed as is

Set 1/T₂ to *reference* instead of *reference_scaled* and refit.

<figure>
<img src="img/t02_09_results_reference_unscaled.png" alt="Results with the reference width imposed without a scale factor">
<figcaption>Unscaled reference: ΔH‡ = 20.80 ± 0.02, ΔS‡ = 0.49 ± 0.04, ΔG‡(298 K) = 20.65 ± 0.004; combined ±0.83, ±2.01, ±0.24.</figcaption>
</figure>

These are the true values to the last digit — because the spectra were
generated with the formyl line and the methyl lines sharing exactly the same
intrinsic width, which is the assumption *reference* makes. On a real
molecule you do not know that, and *reference_scaled* lets the data say. Note
again that the best result here comes with the largest combined uncertainty:
the budget measures how much the result rests on the assumption, not how far
it is from the truth.

## Summary

| set-up | ΔH‡ (kcal/mol) | ΔS‡ (cal/mol/K) | ΔG‡(298 K) (kcal/mol) | combined ± on ΔH‡ |
|---|---|---|---|---|
| true | 20.79 | 0.48 | 20.65 | |
| A naive (1/T₂ free, no weights, rigid shift) | 20.98 ± 0.13 | 0.93 ± 0.33 | 20.70 ± 0.04 | 0.22 |
| B + noise window | 20.72 ± 0.13 | 0.30 ± 0.31 | 20.63 ± 0.03 | 0.22 |
| C + reference peak, scaled | 20.75 ± 0.03 | 0.36 ± 0.07 | 20.64 ± 0.01 | 0.67 |
| D + alignment (tutorial 1) | 20.74 ± 0.03 | 0.36 ± 0.07 | 20.64 ± 0.01 | 0.67 |
| E reference unscaled | 20.80 ± 0.02 | 0.49 ± 0.04 | 20.65 ± 0.004 | 0.83 |

Every set-up gets ΔG‡ within 0.05 kcal/mol; the choices decide how sharp
ΔH‡ and ΔS‡ are and which assumption the uncertainty is charged to. The
recommended order on your own data is the one above: find a signal-free
window, find a non-exchanging line for 1/T₂, align on it, and check the
result with the linewidth free as a control.
