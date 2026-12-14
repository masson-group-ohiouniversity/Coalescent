# Tutorial 1 — Two singlets, one barrier

The whole workflow on the classic case: the restricted rotation of
N,N-dimethylformamide (DMF), seen through its two N-methyl singlets. You will
load a workbook of ten variable-temperature spectra, apply a configuration in
which every choice has been made, press *Fit all regions*, and read ΔG‡, ΔH‡
and ΔS‡ with their error budget. Each choice is explained as it comes. About
ten minutes; the fit itself takes well under a minute.

**Files** (in the `tutorials` folder of Coalescent, or download them here):
[tutorial_01.xlsx](tutorial_01.xlsx), the spectra, one sheet per temperature;
[tutorial_01.json](tutorial_01.json), the configuration. The spectra are
synthetic, made with known values, so you can check the result at the end.

## The system

Rotation about the amide C–N bond of DMF exchanges the two N-methyl groups.
The two rotamers are the same molecule, so the populations are exactly 1:1,
and the two N-CH₃ singlets at 2.97 and 2.88 ppm (36 Hz apart at 400.13 MHz)
broaden, merge near 408 K and sharpen into one line. The formyl CH at 7.95 ppm
does not exchange: it stays sharp at every temperature and serves as the
reference for the intrinsic linewidth. The workbook also carries residual DMSO
at 2.50 ppm, a broad water line near 3.33 ppm, noise, a little baseline roll
and a small referencing drift from spectrum to spectrum, as a real series
would.

| | ΔH‡ | ΔS‡ | ΔG‡(298.15 K) |
|---|---|---|---|
| true values the spectra were made with | 20.79 kcal/mol (87.0 kJ/mol) | 0.48 cal/mol/K (2.0 J/mol/K) | 20.65 kcal/mol (86.40 kJ/mol) |

## Step 1 — Look at the data first

Start the program (`python3 coalescent.py`; the page opens in your browser).
Under **1 Data**, choose `tutorial_01.xlsx` with the file picker. The chip in
the header reads *tutorial_01.xlsx — 10 temperatures* and the stack appears:
coldest spectrum at the bottom, hottest at the top, ppm decreasing to the
right as on a spectrometer.

<figure>
<img src="img/t01_02_loaded.png" alt="The page after loading the workbook: the Data step with the temperature table on the left, the stack of ten spectra on the right">
<figcaption>The workbook alone. The temperatures were read from the sheet names (350 K, 360 K, …) and listed under <em>Temperatures (10)</em>; the stack shows the two N-methyl singlets near 2.9 ppm merging with temperature, the formyl singlet at 7.95 ppm that never changes, water near 3.3 ppm and DMSO at 2.5 ppm.</figcaption>
</figure>

Things to check at this stage, on any data set:

- **Temperatures.** Open *Temperatures (10)*: each sheet and the temperature
  read from its name. If a name does not carry the temperature, type it; if
  the names are in °C, switch *Units* to °C and press *re-read from tab
  names*; press *Apply temperatures* after any change.
- **Spectrometer (MHz).** 400.13 here. It converts ppm to Hz, so a wrong value
  shifts every rate.
- **Thermocouple uncertainty.** Random (spectrum to spectrum) 0.5 K and
  systematic (one offset for the whole series) 1.0 K are the defaults. They
  do not enter the fit; they enter the error budget at the end.
- **Units.** kcal/mol and cal/mol/K, or kJ/mol and J/mol/K; you can switch at
  any time, results re-render.
- **The stack.** Scroll with two fingers (or the mouse wheel) over it to make
  the traces taller or shorter; the spacing stays. Drag on the ppm axis to
  zoom, double-click to come back.

## Step 2 — Apply the configuration

Choose `tutorial_01.json` with the same file picker. (If you have moved the
three files out of the Coalescent folder, choose the JSON *together with* the
workbook, in one selection: the configuration is then applied to it.) A
message says *Set up from tutorial_01.json: 1 region and the settings
applied. Press Fit all regions.* Before pressing it, see what the
configuration filled in.

### Preprocessing

<figure>
<img src="img/t01_03_preprocessing.png" alt="The Preprocessing step filled in by the configuration">
<figcaption><strong>2 Preprocessing</strong> after the configuration: normalisation to the tallest peak, one alignment offset per spectrum, the formyl CH as reference peak for 1/T₂, and the signal-free window for the noise.</figcaption>
</figure>

- **Normalise: to tallest peak.** Each spectrum is scaled to its highest
  point, so spectra recorded with different gains are comparable. (The fit
  has its own amplitude per spectrum anyway; this is for the display and the
  noise estimate.)
- **Baseline correct** is left off. The region fit carries its own straight
  baseline for every spectrum; the global correction is for baselines that
  roll across the whole spectrum.
- **Manual alignment.** The configuration asked for every spectrum to be
  aligned on the formyl CH at 7.95 ppm (`align_ppm`), and the result is the
  list of offsets, +0.0010 ppm for 350 K down to −0.0003 for 380 K: the
  referencing drift between spectra, now removed. With your own data you
  would do this with *drag* or *calibrate* on one spectrum at a time, or let
  the fit absorb the drift (see the region's *rigid shift per spectrum*
  below); *reset all* undoes it.
- **Non-exchanging peaks → pin 1/T₂.** The window 7.88–8.02 ppm holds the
  formyl singlet. Its width at each temperature is the intrinsic linewidth
  1/T₂ (relaxation, field inhomogeneity, unresolved couplings) that the
  exchange broadening sits on top of. The line below the window reports it
  as a full width at half maximum, 0.67 to 0.83 Hz across the series (1/T₂ =
  π × FWHM, 2.1 to 2.6 s⁻¹). Without a reference the fit has to separate the
  intrinsic width from the exchange width on its own, which it can do only
  where exchange is slow.
- **Signal-free window → noise weighting.** 5.50–7.00 ppm has no signal.
  The noise measured there weights each spectrum in the fit and lets the
  program tell a good fit from a bad one (the misfit figures in the report).

### Regions

<figure>
<img src="img/t01_04_region.png" alt="The Regions step with the single region NCH3 rotation">
<figcaption><strong>3 Regions</strong>: one region, <em>NCH3 rotation</em>, from 2.78 to 3.08 ppm, with its two sites, equal populations and the intrinsic linewidth taken from the reference peak.</figcaption>
</figure>

A region is a window of the spectrum that one exchange process explains. This
one is 2.78–3.08 ppm, wide enough to hold both singlets with their feet at the
coldest temperature and the coalesced line at the hottest, and nothing else.
In the stack it is shaded, with a dotted line at each site; press *zoom to
selected region* to see it closely.

<figure>
<img src="img/t01_05_zoom.png" alt="The stack zoomed to the region 2.735 to 3.125 ppm, the two singlets merging with temperature">
<figcaption>The region, zoomed. The two singlets are sharp at 350 K, merge into one broad hump near 410 K and sharpen into one line by 440 K. <em>full range</em> brings the whole spectrum back.</figcaption>
</figure>

- **Sites.** A at 2.97 ppm and B at 2.88 ppm, singlets (*mult* blank, no
  J), population 1 each. The shifts are where the lines sit at the coldest
  temperature; the fit refines them. On your own data *find sites* proposes
  them from the coldest spectrum and *detect J* looks for a splitting.
- **Populations: equal.** The two rotamers are symmetry-related, so
  *equal* is the physics, not a convenience. For unequal populations, see
  tutorial 4.
- **1/T₂: reference_scaled.** The intrinsic width of each spectrum is the
  reference peak's width times one factor fitted for the whole series: the
  methyl protons may relax a little differently from the formyl proton, and
  one factor absorbs that.
- **rigid shift per spectrum** is off: the alignment above already took the
  referencing drift out. Without an alignment peak, leave it on, and the fit
  allows every spectrum its own small shift.
- **Exchange: classical (passive J)**, the ordinary case; *Link group* and
  *Processes* are blank: one region, one process (tutorials 3 and 6).

## Step 3 — Fit

Press **Fit all regions**. A progress bar runs through the per-temperature
fits and then the global fit; the status reads *Fit complete* and the stack
shows the fitted lineshape in red over every spectrum.

<figure>
<img src="img/t01_06_fitted.png" alt="The stack after the fit, the red fitted lineshapes over the black spectra">
<figcaption>After the fit: data in black, fit in red, at every temperature. The page scrolls down to the results.</figcaption>
</figure>

What happened: first every spectrum was fitted on its own, which gives a rate
constant at each temperature where it is determined; then all ten spectra
were fitted at once with one ΔH‡ and one ΔS‡ shared by the whole series, each
spectrum keeping its own amplitude, baseline and shift offsets. The numbers
you read are from that global fit; the per-temperature rates are the points
on the Eyring plot.

## Step 4 — Read the result

<figure>
<img src="img/t01_08_results.png" alt="The results card: the four boxes and the error budget">
<figcaption>The results card of the region. The boxes carry the formal fit errors; the error budget below them is what to quote.</figcaption>
</figure>

| | ΔH‡ (kcal/mol) | ΔS‡ (cal/mol/K) | ΔG‡(298.15 K) (kcal/mol) |
|---|---|---|---|
| true | 20.79 | 0.48 | 20.65 |
| fitted, formal error | 20.74 ± 0.03 | 0.36 ± 0.07 | 20.64 ± 0.01 |
| fitted, combined error | 20.74 ± 0.67 | 0.36 ± 1.60 | 20.64 ± 0.19 |

ΔG‡ is right to 0.01 kcal/mol. ΔH‡ is 0.05 low and ΔS‡ 0.12 low, and they
miss together: the two are almost perfectly correlated (the Eyring intercept
is an extrapolation to infinite temperature), so an error in one is
compensated by the other and ΔG‡ near the measured range is left untouched.
This is why ΔG‡ is the robust number from a lineshape analysis and ΔH‡ and
ΔS‡ are to be quoted together, with their uncertainties.

**The error budget** lists what the uncertainty is made of, one row per
source, and combines them in quadrature in the last row:

- *fit statistics* — the formal error of the global fit, ±0.03 kcal/mol on
  ΔH‡. Alone it would overstate the precision twenty-fold.
- *scatter of the rates about the line* — how far the per-temperature rates
  scatter about the Eyring line beyond what their own errors explain; here
  none (σ_sys = 0).
- *temperature calibration* — the thermocouple errors from step 1,
  propagated through the line. A systematic offset of 1 K moves ΔS‡
  directly.
- *1/T₂ assumption* — the linewidth was imposed from the formyl peak; this
  row is how much the result moves if that width is 10 % off. It dominates
  here, as it usually does when 1/T₂ comes from a reference: the exchange
  broadening at the cold end is small, and a tenth of the intrinsic width
  taken from it or added to it tilts the Eyring line.
- *combined (quadrature)* — the uncertainty to quote: ΔH‡ = 20.74 ±
  0.67 kcal/mol, ΔS‡ = 0.4 ± 1.6 cal/mol/K, ΔG‡(298 K) = 20.64 ±
  0.19 kcal/mol. The saved figures and the text report quote these same
  numbers.

<figure>
<img src="img/t01_09_eyring.png" alt="The Eyring plot: ln(k/T) against 1000/T with the line of the global fit">
<figcaption>The Eyring plot. Points are the rates fitted temperature by temperature with their error bars, largest at the ends where exchange is slowest and fastest; the line is the global fit. The three buttons draw the global fit's line or a regression through the points instead; double-clicking a point removes it and refits the line (tutorial 7).</figcaption>
</figure>

<figure>
<img src="img/t01_10_panels.png" alt="Fits at each temperature: one panel per spectrum, data in black, fit in red">
<figcaption>Fits at each temperature, data in black and fit in red. Look at these before quoting anything: a structured residual (a shoulder the fit cannot follow, a line that is too narrow) means the model is wrong, usually a multiplet treated as a singlet or an impurity inside the window.</figcaption>
</figure>

The *text report* tab holds the full report, with the intrinsic linewidths,
the misfit of every spectrum, the consistency checks and the warnings; read
it before quoting a number.

## Step 5 — Save

Under **3 Regions**, below *Fit complete*, type a folder in *Save results
to* (the default is `~/Coalescent_results`) and press **save**.

<figure>
<img src="img/t01_11_saved.png" alt="The Regions step after the save, the save row and its confirmation">
<figcaption>The save row after the fit; the message below it lists what was written.</figcaption>
</figure>

Eight files are written. `NCH3_rotation_eyring.png` and
`NCH3_rotation_free_energy.png` are the publication figures, quoting the
combined uncertainty; `NCH3_rotation_fits.png` the panels above;
`NCH3_rotation_rates.csv` the rate at each temperature with its error and
ΔG‡(T); `NCH3_rotation_results.json` and `all_results.json` every number,
including the error budget; `summary.txt` the text report; and
`coalescent_session.json`, which reopens this analysis exactly as it is now:
choose it in the file picker.

## Step 6 — A figure for the paper

Under **4 Figures**, type which spectra to show, bottom to top, as one line
per region: `1: 350, 390, 400, 410, 420, 440`, press *make figure*, and a
stack of those six fitted spectra is written as `figure_stack.png` to the
results folder, 3.3 inches wide for a single column.

<figure>
<img src="img/t01_12_figure.png" alt="The Figures step with the preview of the stack">
<figcaption>The publication stack: the chosen temperatures, data in black, fit in red, one column.</figcaption>
</figure>

## The same from the command line

```bash
python3 coalescent.py fit tutorials/tutorial_01.json
```

prints the report, writes the same files to `coalescent_results/` and gives
the same numbers to the last digit: the page and the command line run the
same code on the same configuration.

## What to try next

- Press *reset all* under Manual alignment and refit: the referencing drift
  is now inside the data. Tick *rigid shift per spectrum* and refit again.
- Switch 1/T₂ to *per_temperature* and refit: the intrinsic width is now a
  free parameter at each temperature. Compare the error budget.
- Narrow the region to 2.84–3.01 ppm and refit: the feet of the lines are
  cut off at the cold end.

Tutorial 2 takes these up one by one.
