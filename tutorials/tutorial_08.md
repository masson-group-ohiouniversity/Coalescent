# Tutorial 8 — Command line, sessions and output files

The same analysis as [tutorial 1](tutorial_01.html), run from the terminal,
and a tour of what it writes: the figures, the tables, the text report and the
session file that brings the analysis back into the page. Use the command
line when you want the analysis to be reproducible from one file, to run
several configurations in a row, or to work on a machine without a browser.

**Files**: [tutorial_08.xlsx](tutorial_08.xlsx) (the DMF spectra of
tutorial 1) and [tutorial_08.json](tutorial_08.json) (its configuration).

## Run it

From the Coalescent folder:

```bash
python3 coalescent.py fit tutorials/tutorial_08.json
```

The workbook is looked up next to the configuration, so the two files can be
anywhere together. The run takes a few seconds and prints the report:

```text
10 tabs read from …/tutorials/tutorial_08.xlsx
   350 K                      350.00 K   1.999-8.499 ppm, 13001 points, step 0.00050 ppm
   …
stack plot -> coalescent_results/stack.png

intrinsic 1/T2 from 1 reference signal(s):
   350K:2.60  360K:2.62  370K:2.47  380K:2.35  390K:2.35  400K:2.30  410K:2.38  420K:2.57  430K:2.20  440K:2.12

=== fitting region 'NCH3 rotation' (600 points/tab) ===

REGION: NCH3 rotation
  window 2.78-3.08 ppm, 2 sites, 10 temperatures (350.0-440.0 K); 10 used for the Eyring analysis

  rate constants from the per-temperature lineshape fit
       T / K     k / s^-1         ±   dG!(T) / kcal/mol      rmse
      350.00        1.118     0.0961             20.52   0.00245
      360.00        2.424     0.0968             20.58   0.00336
      …
      440.00          544       2.97             20.59   0.00532

  ACTIVATION PARAMETERS  [global lineshape fit (shared dH!, dS!)]
    dH! =    20.74 ± 0.03 kcal/mol
    dS! =     0.36 ± 0.07 cal/mol/K
    corr(dH!, dS!) = +0.9986
    dG!(298.15 K) = 20.64 ± 0.01 kcal/mol
    dG!(404.9 K) = 20.60 ± 0.001 kcal/mol   <- best-determined temperature

  cross-check [ordinary least-squares ln(k/T) vs 1/T]
    dH! =    20.38 ± 0.10 kcal/mol   dS! =   -0.53 ± 0.25 cal/mol/K   dG!(298) = 20.54 kcal/mol
    chi2 of the global fit / chi2 of the independent per-temperature fits = 1.002

  systematic error in 1/T2 (the intrinsic linewidth), ±10%
    moves dH!      by 0.64 kcal/mol
    moves dS!      by 1.56 cal/mol/K
    moves dG!(298) by 0.18 kcal/mol
    …

  temperature calibration (random 0.5 K, systematic 1.0 K), propagated to first order
    adds  ±0.16 kcal/mol to dH!, ±0.33 cal/mol/K to dS!, ±0.07 kcal/mol to dG!(298)

  i 298.15 K is outside the measured range, so dG!(298) is an extrapolation

  ERROR BUDGET  dH!, dS!, dG!(298)
    source of uncertainty                                           ±dH        ±dS   ±dG(298)
    fit statistics (lineshape fit)                                 0.03       0.07       0.01
    scatter of the rates about the line (σ_sys = 0.00)             0.04       0.11       0.01
    temperature calibration (±1 K systematic, ±0.5 K random)       0.16       0.33       0.07
    1/T₂ assumption (reference peak ±10%)                          0.64       1.56       0.18
    combined (quadrature)                                          0.67       1.60       0.19

session -> coalescent_results/coalescent_session.json  (open it in the interface to see this analysis)

written to coalescent_results/  (energies in kcal/mol, entropies in cal/mol/K)
```

These are the numbers of tutorial 1 to the last digit: the page and the
command line run the same code on the same configuration. The report says a
few things the page shows elsewhere: the rate at every temperature with its
error and ΔG‡(T); the **best-determined temperature**, 405 K here, where the
ΔH‡/ΔS‡ correlation leaves ΔG‡ least uncertain (±0.001 kcal/mol against
±0.01 at 298 K, which is outside the measured range and therefore an
extrapolation, as the line marked *i* says); the ordinary regression through
the rates as a cross-check of the global fit; and the ratio of the global
fit's χ² to that of the independent per-temperature fits, about 1 when the
rates are consistent with one Eyring line.

Options: `--outdir FOLDER` (default `coalescent_results`), `--units kJ` or
`kcal` (overrides the configuration), `--inspect` (write only the stack
figure, to check the windows before fitting), `--verbose` (optimiser
iterations), and `python3 coalescent.py fit --example` prints an annotated
configuration to start from. `python3 -m coalescent fit …` is the same
command.

## What is written

| file | what it is |
|---|---|
| `stack.png` | the preprocessed spectra with the region windows, written before the fit (what `--inspect` stops at) |
| `NCH3_rotation_fits.png` | the data and the fit at every temperature |
| `NCH3_rotation_eyring.png` | ln(k/T) against 1/T with the line of the global fit and the combined uncertainty in the legend |
| `NCH3_rotation_free_energy.png` | ΔG‡(T) at every temperature from the fitted rate, with the line |
| `NCH3_rotation_rates.csv` | T, k, its error, ΔG‡(T), the residual of the fit, and whether the temperature entered the Eyring analysis |
| `NCH3_rotation_results.json` | every number: the global fit with its covariance, the line in use, the per-temperature rates, the error budget as the page shows it, the fitted parameters, the diagnostics, the units |
| `all_results.json` | the same for every region (and every link group) in one file |
| `summary.txt` | the report above, for every region |
| `coalescent_session.json` | the analysis itself: the spectra by name and content, the preprocessing, the regions, the results |

<div class="figrow">
<figure>
<img src="img/t08_03_cli_stack.png" alt="stack.png written by the command line">
<figcaption><code>stack.png</code>: the preprocessed spectra and the region window.</figcaption>
</figure>
<figure>
<img src="img/t08_04_cli_eyring.png" alt="The Eyring figure written by the command line">
<figcaption><code>NCH3_rotation_eyring.png</code>, quoting the combined uncertainty.</figcaption>
</figure>
<figure>
<img src="img/t08_05_cli_free_energy.png" alt="The free-energy figure written by the command line">
<figcaption><code>NCH3_rotation_free_energy.png</code>: ΔG‡(T) point by point, with the line.</figcaption>
</figure>
</div>

Region names become file names with spaces turned into underscores. A link
group ([tutorial 3](tutorial_03.html)) adds `group_<name>_eyring.png`,
`group_<name>_free_energy.png` and `group_<name>_results.json`; a region with
fitted populations ([tutorial 4](tutorial_04.html)) adds `_vanthoff.png` and
`_populations.png`.

## Back into the page

Start the interface (`python3 coalescent.py`) and choose
`coalescent_results/coalescent_session.json` in the file picker. The spectra
are found again by name and content, the settings and regions are put back,
and the results appear without refitting: you can kill points, switch the
Eyring line, change the units, save figures.

<figure>
<img src="img/t08_01_session_restored.png" alt="The page after opening the command line's session file">
<figcaption>The command line's session opened in the page: the same stack, the same region, the results as computed.</figcaption>
</figure>

<figure>
<img src="img/t08_02_results.png" alt="The results card after the session was restored">
<figcaption>The results card restored from the session, identical to tutorial 1's.</figcaption>
</figure>

The page's own *save* writes the same set of files, plus the publication
stack of step 4, so a session saved from the page can be rerun from the
terminal with its configuration and the other way round.

## Editing the configuration

The configuration is plain JSON. The keys are listed in section 4 of the
[manual](../manual.html); the ones you will touch most:

- `excel` — the workbook, or a folder of CSV files (one per temperature), or
  a glob such as `"data/*.csv"`.
- `temperature.regex` and `temperature.unit` — how the temperature is read
  from the sheet or file names; `temperature.map` for names without a number.
- `preprocess.align_ppm`, `preprocess.reference_peak_ppm`,
  `preprocess.noise_window_ppm` — the choices of tutorials 1 and 2.
- `regions[].sites[]` — label, `shift_ppm`, `couplings`, `fit_dshift_dT`;
  `regions[].population_model`, `r2_mode`, `exchange_mode`, `j_mutual`,
  `processes`, `link`.

A configuration file can be opened in the page at any time: the picker turns
it into a set-up and you press *Fit all regions* — that is how every tutorial
starts.
