# Tutorial 3 — Coupled multiplets and link groups

Two conformers that interconvert, each giving two signals: a singlet and a
doublet. The singlets of the two conformers are 240 Hz apart and coalesce
near 327 K; the doublets are 40 Hz apart and coalesce near 305 K. Both pairs
are driven by the same rate constant, so they must return the same barrier.
You will enter a coupling for the doublets, fit the two regions separately,
check that they agree, and then link them into one joint fit of all the
spectra with a single ΔH‡ and ΔS‡.

**Files**: [tutorial_03.xlsx](tutorial_03.xlsx), eleven spectra from 260 to
360 K at 400.13 MHz, TMS at 0 ppm as the reference peak;
[tutorial_03.json](tutorial_03.json), the two regions already linked. True
values: ΔH‡ = 15.50 kcal/mol, ΔS‡ = 1.00 cal/mol/K, ΔG‡(298.15 K) =
15.20 kcal/mol. If you have not done [tutorial 1](tutorial_01.html), do it
first: the steps common to every analysis are explained there.

## The data

Choose `tutorial_03.json` in the file picker (with `tutorial_03.xlsx` if the
files are not in the Coalescent folder) and look at the stack before
fitting.

<figure>
<img src="img/t03_01_stack.png" alt="The stack of eleven spectra with the two regions shaded">
<figcaption>Conformer A gives the singlet at 4.20 ppm and the doublet at 1.40 ppm; conformer B the singlet at 3.60 ppm and the doublet at 1.30 ppm. The two regions are shaded; the singlets are still separate at 320 K where the doublets have long merged.</figcaption>
</figure>

The preprocessing is the one of tutorial 1 with other numbers: every spectrum
aligned on TMS (`align_ppm` 0.00), the TMS line as reference peak for 1/T₂
(window −0.06 to 0.06 ppm), the noise read between 5.6 and 6.8 ppm.

## The regions

<figure>
<img src="img/t03_02_regions.png" alt="The two region cards: the singlets with no J, the doublets with J = 6.8 Hz in each site, both in link group ring">
<figcaption>Two regions. The doublets' sites carry J = 6.8 Hz in the <em>J / Hz</em> box with the <em>mult</em> box left blank; both regions have the same word in <em>Link group</em>.</figcaption>
</figure>

- **The singlets**, 3.40–4.40 ppm, sites A at 4.20 and B at 3.60 ppm: an
  ordinary two-site case, nothing to add.
- **The doublets**, 1.20–1.50 ppm, sites A at 1.40 and B at 1.30 ppm, each
  with **J / Hz = 6.8**. One coupling constant per splitting is enough: with
  *mult* blank, one J means a doublet, two J values a doublet of doublets,
  and so on. *mult* (d, t, q, dt, …) says the pattern explicitly when you
  prefer, with one J per letter. On your own data, *detect J* reads the
  splitting off the coldest spectrum.
- A coupling to a partner that is **not** exchanging is a *passive* J: the
  multiplet lines each exchange with their counterparts and the splitting
  survives at fast exchange. That is the case here and the default
  *Exchange: classical (passive J)*. When the coupled partners exchange with
  each other, the splitting collapses and the *mutual* engine is needed
  ([tutorial 5](tutorial_05.html)).
- **Link group: ring** in both regions. Regions with the same word are
  fitted together after their own fits.

## Fit, and compare the two regions first

Press *Fit all regions*. The results panel gets one tab per region and one
for the group.

<div class="figrow">
<figure>
<img src="img/t03_03_singlets_results.png" alt="Results of the singlets region">
<figcaption>The singlets alone: ΔH‡ = 15.46 ± 0.03 kcal/mol, ΔS‡ = 0.86 ± 0.10 cal/mol/K, ΔG‡(298 K) = 15.20 kcal/mol; combined ±0.37, ±1.10, ±0.06.</figcaption>
</figure>
<figure>
<img src="img/t03_04_doublets_results.png" alt="Results of the doublets region">
<figcaption>The doublets alone: ΔH‡ = 15.43 ± 0.02, ΔS‡ = 0.78 ± 0.06, ΔG‡(298 K) = 15.20; combined ±0.45, ±1.41, ±0.06.</figcaption>
</figure>
</div>

The two regions agree on ΔG‡ to 0.01 kcal/mol and on ΔH‡ within their
combined uncertainties, although they are 2.8 ppm apart, coalesce 22 K apart
and one of them is a pair of doublets. This is the check you want on real
data: two signals of the same process that disagree beyond their error
budgets mean the model is wrong somewhere, not that the molecule has two
barriers.

<figure>
<img src="img/t03_05_doublets_panels.png" alt="Fits at each temperature for the doublets region">
<figcaption>The doublets at each temperature. The splitting is resolved at the cold end, lost in the exchange broadening in the middle, and back as a single doublet at the averaged shift at the hot end: the passive-J picture.</figcaption>
</figure>

## The link group

<figure>
<img src="img/t03_06_group.png" alt="The group tab: the joint-fit boxes and the error budget with the disagreement row">
<figcaption>The <em>group ring</em> tab: every spectrum of both regions fitted at once with one shared ΔH‡ and ΔS‡; each region keeps its own shifts, offsets, baseline and linewidths. ΔH‡ = 15.45 ± 0.01 kcal/mol, ΔS‡ = 0.83 ± 0.05 cal/mol/K, ΔG‡(298 K) = 15.20; combined ±0.13, ±0.30, ±0.05.</figcaption>
</figure>

The joint fit is not an average of the two results. All 22 spectra are fitted
together under one Eyring law, so each temperature constrains the rate
through whichever pair is most sensitive to it there: the doublets around
305 K, the singlets around 327 K. The error budget has one row the regions'
budgets lack, *disagreement between the 2 regions*: the standard deviation of
the regions' own values (0.02 kcal/mol on ΔH‡ here), which is what the data
themselves say about the consistency of the analysis. It also lacks one row:
the 1/T₂ sensitivity is computed region by region, so it is quoted with the
regions, not with the group.

<figure>
<img src="img/t03_07_group_eyring.png" alt="The group's Eyring plot with the points of both regions and one line">
<figcaption>The group's Eyring plot: the per-temperature rates of both regions, one colour per region, and the single line of the joint fit. Points of either region can be killed by double-clicking; the region's own plot follows.</figcaption>
</figure>

| | ΔH‡ (kcal/mol) | ΔS‡ (cal/mol/K) | ΔG‡(298.15 K) (kcal/mol) |
|---|---|---|---|
| true | 15.50 | 1.00 | 15.20 |
| singlets | 15.46 ± 0.37 | 0.86 ± 1.10 | 15.20 ± 0.06 |
| doublets | 15.43 ± 0.45 | 0.78 ± 1.41 | 15.20 ± 0.06 |
| link group, joint fit | 15.45 ± 0.13 | 0.83 ± 0.30 | 15.20 ± 0.05 |

Saving writes each region's files and, for the group, `group_ring_eyring.png`,
`group_ring_free_energy.png` and `group_ring_results.json`. The command line
does the same from the configuration:

```bash
python3 coalescent.py fit tutorials/tutorial_03.json
```

## When regions must not be linked

Link only regions that report on the *same* kinetic event. Two signals of one
conformational exchange, yes; a methyl rotation and a ring flip, no, even if
they sit in the same spectrum ([tutorial 6](tutorial_06.html) treats two
processes in one window). A region whose A and B labels run the other way
round from the first region's is detected from its populations and refitted
in the common direction; the group tab says so when it happens.
