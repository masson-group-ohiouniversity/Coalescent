# Tutorial 4 — Uneven populations

When the two exchanging sites are not equally populated, the same spectra
carry two results: the barrier from the exchange broadening, and the
ground-state thermodynamics from how the populations change with temperature.
You will fit a 70:30 pair of doublets whose populations follow a van 't Hoff
law, read ΔH° and ΔS° next to ΔH‡ and ΔS‡, and get the barrier of the reverse
step by detailed balance. This tutorial works in kJ/mol.

**Files**: [tutorial_04.xlsx](tutorial_04.xlsx), eleven spectra from 238 to
338 K; [tutorial_04.json](tutorial_04.json). The workbook holds two regions.
Region A is a pair of equal singlets (true ΔH‡ = 52.0 kJ/mol, ΔS‡ =
−15.0 J/mol/K, ΔG‡(298.15 K) = 56.47 kJ/mol), the ordinary case of tutorial 1.
Region B is the one this tutorial is about: a doublet at 1.72 ppm (site C)
exchanging with a doublet at 1.48 ppm (site D), J = 7 Hz, with true
ΔH‡ = 64.0 kJ/mol, ΔS‡ = 10.0 J/mol/K, ΔG‡(298.15 K) = 61.02 kJ/mol for C → D
and a ground state ΔH° = 5.0 kJ/mol, ΔS° = 10.0 J/mol/K, so that
K = p(D)/p(C) runs from 0.26 at 238 K to 0.49 at 338 K (about 70:30 at room
temperature).

## The data and the regions

<figure>
<img src="img/t04_01_stack.png" alt="The stack with both regions shaded">
<figcaption>Region A near 3 ppm, region B near 1.6 ppm, the non-exchanging reference singlet at 4.60 ppm. The units selector under <strong>1 Data</strong> is on kJ/mol, as the configuration asked.</figcaption>
</figure>

<figure>
<img src="img/t04_02_regions.png" alt="The two region cards; region B with populations thermo and the sites' r2 scale">
<figcaption>Region B: sites C and D with J = 7 Hz each, <em>Populations: thermo</em>, 1/T₂ from the reference peak. Site D has a relative linewidth of 1.2 (the configuration's <code>r2_scale</code>, listed under the card): its intrinsic line is a little broader than C's.</figcaption>
</figure>

The choice that matters is **Populations**:

- *equal* — fixed at 1:1, the right choice for a symmetric exchange such as
  tutorial 1's; it is not a fit.
- *thermo* — the populations at every temperature are tied to one ΔH° and
  ΔS° by the van 't Hoff law, fitted together with the barrier. This is the
  usual choice for two conformers of unequal energy. It is what region B uses.
- *free* — each temperature gets its own populations, no law imposed. Use it
  to check *thermo*: if the free populations do not fall on a line in the
  van 't Hoff plot, something other than a two-state equilibrium is going on.
- *fixed* — the populations typed in the sites' boxes, at every temperature.

Where the lines are resolved, the populations come from the integrals. Where
exchange has merged them, the single line sits at the population-weighted
mean shift, so the hot spectra still pin K even though they carry no rate.

## The results of region B

<figure>
<img src="img/t04_03_results.png" alt="The results card of region B: van 't Hoff cards, Eyring boxes with the error budget, and the reverse step">
<figcaption>Region B, top to bottom: the ground state C ⇌ D, the forward barrier C → D with its error budget, and the reverse barrier D → C.</figcaption>
</figure>

| | fitted | true |
|---|---|---|
| ΔH° (kJ/mol) | 4.99 ± 0.33 (combined ± 0.46) | 5.0 |
| ΔS° (J/mol/K) | 10.0 ± 1.0 (combined ± 1.4) | 10.0 |
| ΔG°(298.15 K) (kJ/mol) | 2.00 ± 0.04 (combined ± 0.06) | 2.02 |
| ΔH‡ C → D (kJ/mol) | 61.9 ± 1.0 (combined ± 2.9) | 64.0 |
| ΔS‡ C → D (J/mol/K) | 3.2 ± 3.4 (combined ± 9.6) | 10.0 |
| ΔG‡(298.15 K) C → D (kJ/mol) | 60.90 ± 0.09 (combined ± 0.25) | 61.02 |
| ΔG‡(298.15 K) D → C (kJ/mol) | 58.90 ± 0.09 | 59.00 |

The ground state comes out right. The barrier's ΔG‡ is right to
0.1 kJ/mol, but ΔH‡ lands 2 kJ/mol low and ΔS‡ 7 J/mol/K low, together,
about two combined standard deviations along the ΔH‡/ΔS‡ correlation. This
is the honest resolution of a lineshape analysis over a 100 K range, and the
reason the manual tells you to quote ΔG‡ at the best-determined temperature
and to give ΔH‡ and ΔS‡ with their uncertainties or not at all.

**The reverse step** is not fitted: it follows from detailed balance,
ΔG‡(D → C) = ΔG‡(C → D) − ΔG°(C → D) = 60.90 − 2.00 = 58.90 kJ/mol, and the
same for ΔH‡ and ΔS‡. Its boxes are built from the same line as the forward
boxes, so the three rows always add up.

<figure>
<img src="img/t04_04_vanthoff.png" alt="The van 't Hoff plot: ln K against 1000/T with the fitted line">
<figcaption>The van 't Hoff plot: ln K from each spectrum, the line of the global fit (slope −ΔH°/R, intercept ΔS°/R). Double-click a point to leave it out; the line and the boxes are refitted over the rest.</figcaption>
</figure>

<figure>
<img src="img/t04_05_eyring.png" alt="The Eyring plot of region B">
<figcaption>The Eyring plot of the forward step. Points exist only where a rate is determined: at the hot end the lines have merged and the spectrum carries populations but no rate.</figcaption>
</figure>

<figure>
<img src="img/t04_06_panels.png" alt="Fits at each temperature for region B">
<figcaption>Region B at each temperature: the minor doublet D grows relative to C as the temperature rises, and both broaden into one line.</figcaption>
</figure>

## Region A, for comparison

<figure>
<img src="img/t04_07_region_a_results.png" alt="Results of region A">
<figcaption>Region A: ΔH‡ = 51.7 ± 1.3 kJ/mol, ΔS‡ = −16.9 ± 4.4 J/mol/K, ΔG‡(298 K) = 56.68 ± 0.10 kJ/mol against 52.0, −15.0, 56.47 true. No van 't Hoff cards: with <em>Populations: equal</em> there is no ground state to report.</figcaption>
</figure>

## On the command line

```bash
python3 coalescent.py fit tutorials/tutorial_04.json
```

gives the same numbers (`"units": "kJ"` is in the configuration) and adds
`region_B_vanthoff.png` and `region_B_populations.png` to the files.
