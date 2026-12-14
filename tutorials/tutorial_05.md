# Tutorial 5 — Mutual exchange

A CH₂ group whose two protons are diastereotopic and coupled to each other,
swapped by a ring inversion. This is *mutual* exchange between coupled
partners: at fast exchange the two protons become equivalent and their
12.5 Hz splitting must vanish. The ordinary (classical) lineshape engine,
which treats a coupling as a splitting into independent lines, cannot describe
that; the density-matrix engine can. You will fit the AB pair with the
*mutual* engine and check it against two methyl singlets driven by the same
rate constant.

**Files**: [tutorial_05.xlsx](tutorial_05.xlsx), eleven spectra from 250 to
350 K at 400.13 MHz; [tutorial_05.json](tutorial_05.json). True values for the
one process behind both regions: ΔH‡ = 12.65 kcal/mol, ΔS‡ = −2.50 cal/mol/K,
ΔG‡(298.15 K) = 13.40 kcal/mol.

## The data

<figure>
<img src="img/t05_01_stack.png" alt="The stack: the AB pair near 3.4 ppm and the methyl singlets near 1 ppm">
<figcaption>H<sub>a</sub> at 3.55 and H<sub>b</sub> at 3.30 ppm, each a doublet with J = 12.5 Hz at the cold end, one singlet at the hot end; the methyl singlets at 1.10 and 0.95 ppm; CHCl₃ at 7.26 ppm as the reference peak, TMS at 0.</figcaption>
</figure>

Both regions are generated from one k(T). The AB pair is 100 Hz apart and
coalesces near 280 K; the methyls are 60 Hz apart and coalesce near 273 K.

## The regions

<figure>
<img src="img/t05_02_regions.png" alt="The two region cards; the CH2 region with Exchange set to mutual and J = 12.5 Hz">
<figcaption>The CH₂ region: two sites H<sub>a</sub> and H<sub>b</sub>, <em>Exchange: mutual</em>, the geminal coupling 12.5 Hz between them. The methyls: the ordinary classical engine.</figcaption>
</figure>

- **Exchange: mutual** declares that the sites are nuclei of one coupled spin
  system and that the kinetic event permutes them. The coupling between them
  goes into the J box of the mutual engine (one number for a pair; the upper
  triangle of the matrix for more nuclei; the configuration key is
  `j_mutual`). The populations are equal by construction: the event is
  degenerate, the molecule is the same before and after.
- **classical (passive J)**, the default, is for couplings to partners that
  do *not* take part in the exchange: each line of the multiplet exchanges
  with its counterpart and the splitting survives at fast exchange
  ([tutorial 3](tutorial_03.html)'s doublets). It is the wrong model here.
- The cost: the density-matrix engine works in a space that grows as 4ⁿ with
  the number of coupled nuclei. Two nuclei are instant, four are fine, six
  take minutes per fit.
- Preprocessing: the CHCl₃ line (7.20–7.32 ppm) gives the intrinsic
  linewidth, the noise is read between 5.5 and 6.8 ppm, no alignment is
  needed (the referencing drift in this set is below 0.001 ppm), so the
  regions keep their rigid shift per spectrum.

## Fit

<figure>
<img src="img/t05_03_ab_results.png" alt="Results of the CH2 region with the mutual engine">
<figcaption>The CH₂ pair with the mutual engine: ΔH‡ = 12.57 ± 0.11 kcal/mol, ΔS‡ = −2.75 ± 0.41 cal/mol/K, ΔG‡(298 K) = 13.39 ± 0.02; combined ±0.19, ±0.62, ±0.05.</figcaption>
</figure>

<figure>
<img src="img/t05_04_ab_panels.png" alt="Fits at each temperature for the CH2 region">
<figcaption>The AB pair at each temperature. Two doublets at 250 K, an AB-type pattern as the exchange sets in, one broad line near 280 K and one sharp singlet at 350 K: the splitting is gone, as the mutual engine predicts.</figcaption>
</figure>

<figure>
<img src="img/t05_05_me_results.png" alt="Results of the methyl region">
<figcaption>The methyl singlets, the control: ΔH‡ = 12.57 ± 0.05 kcal/mol, ΔS‡ = −2.76 ± 0.20 cal/mol/K, ΔG‡(298 K) = 13.40 ± 0.01; combined ±0.25, ±0.86, ±0.05.</figcaption>
</figure>

| | ΔH‡ (kcal/mol) | ΔS‡ (cal/mol/K) | ΔG‡(298.15 K) (kcal/mol) |
|---|---|---|---|
| true | 12.65 | −2.50 | 13.40 |
| CH₂ pair, mutual engine | 12.57 ± 0.19 | −2.75 ± 0.62 | 13.39 ± 0.05 |
| methyls, classical engine | 12.57 ± 0.25 | −2.76 ± 0.86 | 13.40 ± 0.05 |

The two regions agree with each other to 0.01 kcal/mol and with the truth
within their combined uncertainties. If the mutual fit of the AB pair had
disagreed with the classical fit of the methyls, the engine would be wrong,
not the data: that is what a control region is for, and it is worth having
one whenever the molecule offers it.

## What the classical engine does with this pair

The test script `tests/test_mutual_roundtrip.py` fits the same AB region
three ways and prints:

```text
  AB classical             dH! =   11.98 +-  1.87   dS! =   -5.04 +-  6.59   dG!(298) =  13.486    7/11 tabs   misfit   1.5
  AB classical +passive J  dH! =   16.37 +-  1.03   dS! =   10.86 +-  3.69   dG!(298) =  13.129    5/11 tabs   misfit   5.6
  AB mutual (Liouville)    dH! =   12.40 +-  0.42   dS! =   -3.46 +-  1.54   dG!(298) =  13.431   10/11 tabs   misfit   1.2
```

With the coupling entered as a passive J, the classical engine keeps the
12.5 Hz splitting at every temperature, cannot fit the hot spectra at all
(misfit 5.6 times the noise, six of eleven temperatures thrown out) and
returns a barrier 0.3 kcal/mol off with the wrong ΔS‡ sign; the fit also runs
for minutes, because no parameter set describes the data. Ignoring the
coupling altogether gets the barrier roughly right from the cold spectra but
with a ten times larger uncertainty. The mutual engine fits all but the
hottest spectrum within the noise. The rule: if the coupled partners are the
ones exchanging, use *mutual*.

## On the command line

```bash
python3 coalescent.py fit tutorials/tutorial_05.json
```

The configuration carries `"exchange_mode": "mutual"` and
`"j_mutual": 12.5` for the CH₂ region; for three or more exchanging nuclei,
`permutation` says which goes where.
