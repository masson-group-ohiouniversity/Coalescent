# Coalescent

[![DOI](https://zenodo.org/badge/github/1496931951.svg)](https://doi.org/10.5281/zenodo.25215578)

Activation parameters from variable-temperature NMR lineshapes.

Coalescent reads a series of spectra recorded at different temperatures — a
multi-tab Excel workbook or one CSV file per temperature — fits the
exchange-broadened lineshape in the regions you choose, and returns ΔH‡, ΔS‡
and ΔG‡ with a full error budget. When the exchanging sites are unequally
populated it also returns the ground-state ΔH°, ΔS° and ΔG° from the same
spectra and the barrier of the reverse step. It is built on the general
N-site Kubo–Sack formalism, with density-matrix engines for mutual exchange
in coupled spin systems and for coupled conformers.

There are two front ends over one fitting code: a graphical interface that
runs locally in your browser, and a command line for scripted analyses.

<p align="center">
<img src="webapp/static/docs/dmf_stack.png" width="300" alt="Variable-temperature spectra of DMF with the fitted lineshapes">
&nbsp;&nbsp;&nbsp;
<img src="webapp/static/docs/dmf_eyring.png" width="380" alt="Eyring plot from the same fit">
</p>

- [MANUAL.md](MANUAL.md) — installation, data formats, the interface step by
  step, the configuration file, output files, how to read the results. The
  same manual in HTML opens from the *manual* link in the application's
  header (`webapp/static/manual.html`). `MANUAL.html` is that page as one
  self-contained file: download it and open it in any browser.
- [METHODS.md](METHODS.md) — what the program does and why.
- [examples/BENCHMARKS.md](examples/BENCHMARKS.md) — recovery of known
  parameters from synthetic test data.

## Quick start

Python 3.10 or newer.

```bash
python3 -m pip install -r requirements.txt
python3 coalescent.py                                  # graphical interface, http://127.0.0.1:8765/  (or: python3 -m coalescent)
python3 examples/make_dmf.py                         # a test workbook with a known answer
python3 coalescent.py fit examples/config_dmf.json         # the same analysis on the command line
python3 tests/validate.py                            # engine self-tests
```

The interface binds to 127.0.0.1 only and needs no network: the plotting
library is bundled.

**Tutorials.** `tutorials/` holds step-by-step tutorials, each a workbook, a
configuration JSON with every choice already made, and a page that walks
through them; open them from the *tutorials* link in the app's header or
start with [tutorials/tutorial_01.html](tutorials/tutorial_01.html).

## Citing

If you use Coalescent in published work, please cite the version you used:

Masson, E. *Coalescent*, version 1.0.0; Zenodo, 2026.
https://doi.org/10.5281/zenodo.25215579

The "Cite this repository" button on the GitHub page gives the reference.

## License

MIT, see [LICENSE](LICENSE). The bundled plotting library
(`webapp/static/vendor/plotly.min.js`, plotly.js 2.35.2) is MIT-licensed by
Plotly, Inc.; its notice is alongside it.
