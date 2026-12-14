# Tutorial 6 — Two processes in one region

Four singlets A, B, C, D acted on by two independent kinetic events: a faster
one that swaps A with B and C with D, and a slower one that swaps A with C
and B with D. Think of an amide rotation and a ring flip in the same
molecule. As the temperature rises the A/B and C/D pairs coalesce first
(four lines become two), then the second event merges what is left (two
become one). One region, one fit, two Eyring lines.

**Files**: [tutorial_06.xlsx](tutorial_06.xlsx), sixteen spectra from 250 to
400 K at 400.13 MHz, formyl CH at 7.95 ppm as the reference peak;
[tutorial_06.json](tutorial_06.json). True values: process 1 (A↔B, C↔D)
ΔH‡ = 15.00 kcal/mol, ΔS‡ = −3.35 cal/mol/K, ΔG‡(298.15 K) = 16.00 kcal/mol;
process 2 (A↔C, B↔D) ΔH‡ = 16.50 kcal/mol, ΔS‡ = −1.68 cal/mol/K,
ΔG‡(298.15 K) = 17.00 kcal/mol. The fit of this tutorial is the longest of
the series, about two minutes.

## The data

<figure>
<img src="img/t06_01_stack.png" alt="The stack zoomed to the region: four singlets at 250 K, two broad lines in the middle, one line at 400 K">
<figcaption>The region 2.85–3.75 ppm. A at 3.60 and B at 3.50 ppm are 40 Hz apart, as are C at 3.10 and D at 3.00; the two pairs are 200 Hz apart. Each pair coalesces first, then the pairs merge.</figcaption>
</figure>

A two-site model cannot describe this: no single rate turns four lines into
two and then into one. Fitting the A/B pair alone in a narrow window would
give the first barrier where the second event is still slow, and nonsense
where it is not.

## The region

<figure>
<img src="img/t06_02_region.png" alt="The region card with four sites and the Processes field filled">
<figcaption>Four sites, equal populations, 1/T₂ from the formyl line, and in <em>Processes</em>: <code>A-B,C-D | A-C,B-D</code>.</figcaption>
</figure>

The **Processes** field lists the independent kinetic events, separated by
`|`. Each event lists the pairs of sites it swaps, by label (or by index),
separated by commas: `A-B,C-D` is one event that exchanges A with B and, at
the same rate, C with D; `A-C,B-D` is the other. Left blank, the field means
the single process every other tutorial assumes, connecting all the sites.
Each process gets its own rate constant at every temperature and its own
ΔH‡ and ΔS‡ in the global fit; the exchange matrix is the sum of the two.

## Fit

<figure>
<img src="img/t06_03_results.png" alt="The results card: the boxes and the error budget of process 1">
<figcaption>The region's card shows process 1: ΔH‡ = 14.98 ± 0.04 kcal/mol, ΔS‡ = −3.41 ± 0.13 cal/mol/K, ΔG‡(298 K) = 16.00 ± 0.002; combined ±0.69, ±2.17, ±0.08. The R² of the points about the line is low (0.86) because of one poorly determined point, see below.</figcaption>
</figure>

<figure>
<img src="img/t06_04_eyring.png" alt="The Eyring plot of process 1">
<figcaption>The Eyring plot of process 1, from the temperatures where its rate is determined: 270 to 350 K, before the pairs have merged, plus one point at 380 K with a huge error bar (k = 309 ± 262 s⁻¹). That point barely weighs in the global fit but it is what the <em>scatter</em> row (±0.53 kcal/mol) and the low R² report; double-click it to leave it out and both tighten.</figcaption>
</figure>

<figure>
<img src="img/t06_05_process2.png" alt="The card of process 2 with its numbers and its own Eyring plot">
<figcaption>Below it, one card per process. Process 2 (A↔C, B↔D): ΔH‡ = 16.51 ± 0.04 kcal/mol, ΔS‡ = −1.64 ± 0.11 cal/mol/K, ΔG‡(298 K) = 17.00 ± 0.01 (formal errors, 13 of 16 temperatures), with its own Eyring plot. Its points span the whole series: the slow event broadens the lines a little even where the fast one dominates.</figcaption>
</figure>

| | ΔH‡ (kcal/mol) | ΔS‡ (cal/mol/K) | ΔG‡(298.15 K) (kcal/mol) |
|---|---|---|---|
| process 1, true | 15.00 | −3.35 | 16.00 |
| process 1, fitted | 14.98 ± 0.69 | −3.41 ± 2.17 | 16.00 ± 0.08 |
| process 2, true | 16.50 | −1.68 | 17.00 |
| process 2, fitted | 16.51 ± 0.04 | −1.64 ± 0.11 | 17.00 ± 0.01 |

Both barriers are recovered to 0.01 kcal/mol in ΔG‡ (process 2's uncertainties in the table are formal: the budget is computed for the process shown in the boxes). Each process is
measured where it is the one changing the lineshape: at 270–350 K the first
event broadens and merges the pairs while the second is too slow to matter;
from 330 K up the pairs have collapsed to two lines and it is the second
event that merges them. The rate table lists the rates of process 1; the
rates of process 2 are the points of its own plot.

<figure>
<img src="img/t06_07_rates.png" alt="The rate table of process 1">
<figcaption>The rate constants of process 1 at every temperature. Struck-through rows are temperatures where that rate is not identifiable: the two coldest, where nothing has broadened yet, and the hot end, where the A/B and C/D pairs have long merged and process 1 leaves no trace in the lineshape. Double-click a row to force it back in.</figcaption>
</figure>

<figure>
<img src="img/t06_06_panels.png" alt="Fits at each temperature">
<figcaption>Four lines, two, one: the fit follows all sixteen spectra with the two shared Eyring laws.</figcaption>
</figure>

The text report says that the series stops short of the second
coalescence: the fastest rate reached for process 2 is about 0.9 of its
coalescence rate. Rates below coalescence come from line broadening alone,
which is the least precise part of the lineshape; a few more spectra above
400 K would tighten process 2.

## When to use this

Two independent events acting on the same signals. Not for a single event
with several steps, and not for two signals of the same event (that is a
link group, [tutorial 3](tutorial_03.html)). Three or more processes are
written the same way, one `|` per event. On the command line the field is
the region key `"processes"`:

```bash
python3 coalescent.py fit tutorials/tutorial_06.json
```
