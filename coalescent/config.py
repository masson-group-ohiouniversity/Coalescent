"""Configuration: JSON (always) or YAML (if pyyaml is installed)."""

from __future__ import annotations

import glob
import json
import os

import numpy as np

from .model import RegionSpec, SiteSpec
from .multiplicity import couplings_from, parse_multiplicity

DEFAULTS = {
    "temperature": {"regex": r"(?P<T>-?\d+(?:[.,]\d+)?)", "unit": "K",
                    "map": None, "sheets": None, "header": None},
    "preprocess": {"normalise": "area", "baseline_als": False,
                   "als_lambda": 1e5, "als_p": 0.001,
                   "align_ppm": None, "align_search_ppm": 0.05,
                   "noise_window_ppm": None, "reference_peak_ppm": None,
                   "reference_multiplicity": None},
    "temperature_error": {"random_K": 0.0, "systematic_K": 0.0},
    "units": "kcal",          # "kcal" -> kcal/mol and cal/mol/K; or "kJ"
}


def _merge(base, over):
    out = dict(base)
    for k, v in (over or {}).items():
        out[k] = _merge(base[k], v) if isinstance(v, dict) and isinstance(
            base.get(k), dict) else v
    return out


def parse_config(text: str, yaml_syntax: bool = False, base_dir: str | None = None) -> dict:
    """A configuration from its text, with the defaults filled in.  Raises
    ValueError when something essential is missing."""
    if yaml_syntax:
        try:
            import yaml
        except ImportError as exc:                      # pragma: no cover
            raise ValueError("YAML config needs pyyaml; use JSON instead "
                             "or `pip install pyyaml`") from exc
        cfg = yaml.safe_load(text)
    else:
        cfg = json.loads(text)
    if not isinstance(cfg, dict):
        raise ValueError("a configuration is a JSON object with 'excel', "
                         "'spectrometer_MHz' and 'regions'")
    for key, default in DEFAULTS.items():
        cfg[key] = _merge(default, cfg.get(key)) if isinstance(default, dict) \
            else cfg.get(key, default)
    if "excel" not in cfg:
        raise ValueError("config needs an 'excel' key")
    src = str(cfg["excel"])
    if base_dir and not os.path.isabs(src) and not (os.path.exists(src) or glob.glob(src)):
        # a relative path is tried next to the config file as well, so that
        # `python coalescent.py fit examples/config_dmf.json` works from the root
        cand = os.path.join(base_dir, src)
        if os.path.exists(cand) or glob.glob(cand):
            cfg["excel"] = cand
    if "spectrometer_MHz" not in cfg:
        raise ValueError("config needs 'spectrometer_MHz' (the 1H frequency, "
                         "used to convert ppm to Hz)")
    if not cfg.get("regions"):
        raise ValueError("config needs at least one entry in 'regions'")
    return cfg


def load_config(path: str) -> dict:
    with open(path) as fh:
        text = fh.read()
    try:
        return parse_config(text, os.path.splitext(path)[1].lower() in (".yaml", ".yml"),
                            os.path.dirname(os.path.abspath(path)))
    except ValueError as exc:
        raise SystemExit(str(exc)) from None


def _mutual_j(j, n):
    """J matrix (Hz) among mutually exchanging nuclei.

    A bare number is taken to be the coupling for every pair, which covers the
    ordinary case of two nuclei with one geminal coupling; otherwise supply the
    upper triangle of the n x n matrix.
    """
    if j is None or j == "":
        return None
    M = np.zeros((n, n))
    if isinstance(j, (int, float)):
        for a in range(n):
            for b in range(a + 1, n):
                M[a, b] = float(j)
        return M
    for a, row in enumerate(list(j)[:n]):
        for b, v in enumerate(list(row)[:n]):
            if b > a and v:
                M[a, b] = float(v)
    return M


def parse_processes(text, sites):
    """'A-B,C-D | A-C,B-D' -> [[(0,1),(2,3)], [(0,2),(1,3)]]: the pairs of
    sites each kinetic event swaps, one event per '|'.  Pairs may name sites
    by label (case-insensitive) or by index.  Blank means the single process
    the rest of the program assumes; the page and the command line share
    this parser."""
    text = (text or "").strip()
    if not text:
        return None
    labels = {str(s.label).strip().lower(): i for i, s in enumerate(sites)}

    def site(tok):
        tok = tok.strip()
        if tok.lower() in labels:
            return labels[tok.lower()]
        try:
            n = int(tok)
        except ValueError:
            raise ValueError(f"process pair names unknown site {tok!r}; "
                             f"sites are {[s.label for s in sites]}")
        if not 0 <= n < len(sites):
            raise ValueError(f"site index {n} out of range")
        return n

    out = []
    for chunk in text.split("|"):
        pairs = []
        for pair in chunk.split(","):
            if not pair.strip():
                continue
            a, b = (x for x in pair.replace("<->", "-").split("-") if x.strip())
            i, j = site(a), site(b)
            if i == j:
                raise ValueError(f"a process cannot swap a site with itself ({pair})")
            pairs.append((i, j))
        if pairs:
            out.append(pairs)
    return out or None


def build_region(rc: dict, sf_mhz: float,
                 fit_shift_offset: bool = True) -> RegionSpec:
    sites = []
    for sc in rc["sites"]:
        cpl = sc.get("couplings", []) or []
        mult = str(sc.get("multiplicity", "") or "")
        if mult:
            # 'multiplicity' says how many lines, 'couplings' how far apart:
            # one J per splitting, expanded here into the flat list the
            # lineshape engine wants
            pattern = parse_multiplicity(mult)
            js = [cpl] if np.isscalar(cpl) else list(cpl)
            cpl = couplings_from(pattern, js)
        sites.append(SiteSpec(
            label=sc.get("label", f"site{len(sites)}"),
            shift_ppm=float(sc["shift_ppm"]),
            multiplicity=mult,
            dshift_dT=float(sc.get("dshift_dT", 0.0)),
            population=float(sc.get("population", 1.0)),
            couplings=cpl,
            r2_scale=float(sc.get("r2_scale", 1.0)),
            fit_shift=bool(sc.get("fit_shift", True)),
            fit_dshift_dT=bool(sc.get("fit_dshift_dT", False)),
        ))
    tmpl = rc.get("exchange_template")
    if rc.get("exchange_mode", "classical") not in ("classical", "mutual",
                                                    "conformers"):
        raise ValueError(f"unknown exchange_mode {rc['exchange_mode']!r}; "
                         "use 'classical', 'mutual' or 'conformers'")
    return RegionSpec(
        name=rc.get("name", "region"),
        ppm_window=tuple(rc["ppm_window"]),
        ppm_windows=({round(float(k), 3): tuple(sorted(float(x) for x in v))
                      for k, v in dict(rc["ppm_windows"]).items()}
                     if rc.get("ppm_windows") else None),
        sites=sites,
        spectrometer_mhz=sf_mhz,
        population_model=rc.get("population_model", "equal"),
        exchange_template=np.array(tmpl, float) if tmpl else None,
        ref_pair=tuple(rc.get("ref_pair", (0, 1))),
        baseline_order=int(rc.get("baseline_order", 1)),
        r2_mode=rc.get("r2_mode", "per_temperature"),
        fit_shift_offset=bool(rc.get("fit_shift_offset",
                                      fit_shift_offset)),
        fit_gaussian=bool(rc.get("fit_gaussian", True)),
        r2_fixed=None,
        t_ref=rc.get("t_ref"),
        k_bounds=tuple(rc.get("k_bounds", (1e-3, 1e9))),
        r2_bounds=tuple(rc.get("r2_bounds", (0.05, 500.0))),
        exchange_mode=rc.get("exchange_mode", "classical"),
        j_matrix=_mutual_j(rc.get("j_mutual"), len(sites)),
        configurations=rc.get("conformers"),
        j_conformers=([_mutual_j(j, len(rc["conformers"][0])) for j in rc["j_conf"]]
                      if rc.get("j_conf") else None),
        conformer_labels=rc.get("conformer_labels"),
        permutation=(tuple(rc["permutation"]) if rc.get("permutation")
                     else None),
        processes=parse_processes(rc.get("processes"), sites),
    )


EXAMPLE = {
    "excel": "VT_data.xlsx",
    "spectrometer_MHz": 400.13,
    "temperature": {
        "regex": "(?P<T>-?\\d+(?:[.,]\\d+)?)",
        "unit": "K",
        "map": {"sheet name with no number in it": 253.15}
    },
    "preprocess": {
        "normalise": "area",
        "baseline_als": False,
        "align_ppm": None,
        "noise_window_ppm": [0.5, 0.9],
        "reference_peak_ppm": None
    },
    "temperature_error": {"random_K": 0.5, "systematic_K": 1.0},
    "units": "kcal",
    "regions": [
        {
            "name": "NCH3 exchange",
            "ppm_window": [2.60, 3.30],
            "population_model": "equal",
            "baseline_order": 1,
            "r2_mode": "per_temperature",
            "_r2_mode_help": "per_temperature | global | reference | reference_scaled -- 'reference' pins 1/T2 to the linewidth of preprocess.reference_peak_ppm and is strongly recommended when any tab is in slow exchange",
            "sites": [
                {"label": "A", "shift_ppm": 3.05, "couplings": []},
                {"label": "B", "shift_ppm": 2.85, "couplings": []}
            ]
        }
    ]
}
