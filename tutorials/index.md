# Tutorials

Each tutorial is three files in this folder: a workbook of variable-temperature
spectra (`tutorial_NN.xlsx`), a configuration with every choice already made
(`tutorial_NN.json`), and the page that walks from the workbook to the fitted
result. Open the JSON in the app's file picker, together with the workbook if
you have moved the files, and press *Fit all regions*; the page explains what
each choice does and what to read in the result. The spectra are synthetic,
so every tutorial states the true values the data were made with.

| | tutorial | what it teaches |
|---|---|---|
| 1 | [Two singlets, one barrier](tutorial_01.html) | the whole workflow on the classic case, N-methyl rotation of DMF: data, preprocessing, one region, the fit, the result, the error budget, saving |
| 2 | [Preprocessing and the intrinsic linewidth](tutorial_02.html) | the same spectra set up naively, then the noise window, the reference peak for 1/T₂, the alignment and the linewidth modes added one at a time, with what each does to the numbers and the error budget |
| 3 | [Coupled multiplets and link groups](tutorial_03.html) | J for a doublet pair, two regions reporting on one process, their agreement, the joint fit of a link group |
| 4 | [Uneven populations](tutorial_04.html) | populations fitted under a van 't Hoff law, ΔH° and ΔS° next to the barrier, the reverse barrier by detailed balance, in kJ/mol |
| 5 | [Mutual exchange](tutorial_05.html) | a coupled CH₂ pair whose protons exchange with each other, the density-matrix engine, the methyl singlets as control, what the classical engine does with the same data |
| 6 | [Two processes in one region](tutorial_06.html) | four singlets swapped by two independent events, the *Processes* field, two Eyring lines from one window |
| 7 | [Defending the numbers](tutorial_07.html) | the error budget row by row, the thermocouple inputs, the three Eyring lines, killing a point, the best-determined temperature, what to write in the paper |
| 8 | [Command line, sessions and output files](tutorial_08.html) | tutorial 1 from the terminal, every file it writes, reopening the session in the page, editing the configuration |

The [manual](../manual.html) is the reference for every control; the
[methods](../methods.html) page describes the models and the error treatment.
