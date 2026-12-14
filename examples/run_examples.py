#!/usr/bin/env python3
"""Rebuild the example workbooks, fit them, and compare with the values they
were built from.  The numbers quoted in MANUAL.md come from this script.

    python examples/run_examples.py             # DMF, conformers, synthetic (a few minutes)
    python examples/run_examples.py --mutual    # also the mutual-exchange round trip (slow)

Writes examples/BENCHMARKS.md and prints the same tables.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime
import importlib
import io
import json
import os
import platform
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import coalescent                                   # noqa: E402  caps BLAS threads first
import numpy as np                            # noqa: E402
import scipy                                  # noqa: E402
from coalescent import cli                               # noqa: E402

T298 = 298.15

# true values in the units the config reports in (kcal/mol & cal/mol/K, or kJ/mol & J/mol/K)
CASES = [
    dict(make="make_dmf", config="config_dmf.json", units="kcal",
         title="DMF_rotation_VT.xlsx -- N,N-dimethylformamide, two equal singlets",
         truth={"NCH3 rotation": dict(dH=20.79, dS=0.48)}),
    dict(make="make_conformers", config="config_conformers.json", units="kcal",
         title="Conformers_VT.xlsx -- one process measured from two different signal pairs",
         truth={"singlets 4.2-3.6": dict(dH=15.50, dS=1.00),
                "doublets 1.4-1.3": dict(dH=15.50, dS=1.00)}),
    dict(make="make_synthetic", config="config_synthetic.json", units="kJ",
         title="VT_synthetic.xlsx -- equal singlets, and coupled doublets whose populations shift with T",
         truth={"region_A": dict(dH=52.0, dS=-15.0),
                "region_B": dict(dH=64.0, dS=10.0, dH0=5.0, dS0=10.0)}),
]


def dg(dH, dS):
    return dH - T298 * dS / 1000.0


def f(v, dp=2):
    return "--" if v is None or not np.isfinite(v) else f"{v:.{dp}f}"


def pm(v, e, dp=2, edp=None):
    edp = dp if edp is None else edp
    if e is not None and np.isfinite(e) and e < 0.5 * 10 ** -edp:
        edp += 1
    return f"{f(v, dp)} ± {f(e, edp)}"


def run_case(case):
    importlib.import_module(case["make"]).build()
    out = tempfile.mkdtemp(prefix="coalescent_bench_")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = cli.main([os.path.join(HERE, case["config"]), "--outdir", out,
                            "--units", case["units"]])
    if rc:
        raise SystemExit(f"{case['config']} failed:\n{buf.getvalue()[-2000:]}")
    rows = []
    for region, tr in case["truth"].items():
        name = region.replace("/", "-").replace(" ", "_")
        with open(os.path.join(out, f"{name}_results.json")) as fh:
            res = json.load(fh)
        rows.append((region, tr, res))
    return rows, buf.getvalue()


def table(case, rows):
    eu = "kcal/mol" if case["units"] == "kcal" else "kJ/mol"
    su = "cal/mol/K" if case["units"] == "kcal" else "J/mol/K"
    L = [f"### {case['title']}", "",
         f"Config `examples/{case['config']}`; energies in {eu}, entropies in {su}.", ""]
    for region, tr, res in rows:
        g, lin, d = res["global"], res["linear_regression"], res["diagnostics"]
        L += [f"**{region}** -- {len(d['temperatures_used_K'])} of {res['n_temperatures']} "
              f"temperatures used; chi2 global / independent = "
              f"{d['chi2_global'] / d['chi2_independent']:.3f}", "",
              "| | ΔH‡ | ΔS‡ | ΔG‡(298.15 K) |", "|---|---|---|---|",
              f"| true | {f(tr['dH'])} | {f(tr['dS'])} | {f(dg(tr['dH'], tr['dS']))} |",
              f"| global lineshape fit | {pm(g['dH'], g['dH_err'])} | {pm(g['dS'], g['dS_err'])} "
              f"| {pm(g['dG_298'], g['dG_298_err'], 2, 3)} |",
              f"| regression through the rates | {f(lin['dH'])} | {f(lin['dS'])} | {f(lin['dG_298'])} |",
              ""]
        if "dH0" in tr and res.get("vant_hoff"):
            v = res["vant_hoff"][0]
            L += [f"Ground state ({v['pair']}, van 't Hoff):", "",
                  "| | ΔH° | ΔS° | ΔG°(298.15 K) |", "|---|---|---|---|",
                  f"| true | {f(tr['dH0'])} | {f(tr['dS0'])} | {f(dg(tr['dH0'], tr['dS0']))} |",
                  f"| global lineshape fit | {pm(v['dH0'], v['dH0_err'])} | {pm(v['dS0'], v['dS0_err'])} "
                  f"| {pm(v['dG0_298'], v['dG0_298_err'], 2, 3)} |", ""]
            rv = res.get("reverse_step")
            if rv:
                L += [f"Reverse barrier by detailed balance: ΔG‡(298.15 K) = "
                      f"{pm(rv['dG_298'], rv['dG_298_err'], 2, 3)} {eu} "
                      f"(forward {f(g['dG_298'])} minus ΔG° {f(v['dG0_298'])})", ""]
    return L


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mutual", action="store_true",
                    help="also run tests/test_mutual_roundtrip.py (slow)")
    a = ap.parse_args(argv)
    md = ["# Benchmarks", "",
          f"Generated by `python examples/run_examples.py` on "
          f"{datetime.date.today().isoformat()} with Coalescent {coalescent.__version__}, "
          f"Python {platform.python_version()}, numpy {np.__version__}, scipy {scipy.__version__}.",
          "",
          "Each workbook is rebuilt by its generator (fixed random seed), fitted with the "
          "config next to it, and compared with the values it was built from.  "
          "\"Global lineshape fit\" is the quoted result: ΔH‡ and ΔS‡ fitted to every "
          "spectrum at once.  \"Regression\" is the ordinary least-squares Eyring line "
          "through the per-temperature rates, printed by the program as a cross-check.", ""]
    for case in CASES:
        print(f"... {case['config']}", flush=True)
        rows, _ = run_case(case)
        md += table(case, rows)
    if a.mutual:
        print("... tests/test_mutual_roundtrip.py (slow)", flush=True)
        p = subprocess.run([sys.executable, os.path.join(ROOT, "tests", "test_mutual_roundtrip.py")],
                           capture_output=True, text=True)
        md += ["### MutualExchange_VT.xlsx -- an AB pair in mutual exchange, and two singlets driven by the same k(T)",
               "", "`python tests/test_mutual_roundtrip.py`:", "", "```", p.stdout.strip(), "```", ""]
    text = "\n".join(md)
    with open(os.path.join(HERE, "BENCHMARKS.md"), "w") as fh:
        fh.write(text)
    print("\n" + text)
    print(f"\nwritten to {os.path.join(HERE, 'BENCHMARKS.md')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
