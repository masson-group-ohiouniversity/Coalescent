"""Session files: what the page needs to reopen an analysis.

Written next to the results by the interface's *save* and by the command
line; read back by the page (loadSession).  A session records where the
spectra are (by name and content, so they are found again after a move),
every setting, the regions, and the results as the page displays them.
"""
from __future__ import annotations

import datetime
import glob
import hashlib
import json
import math
import os
import re
import subprocess

import numpy as np

from . import __version__

APP_ID = "coalescent"
MARKER = "coalescent_session"          # files from before 1.0 carry "dnmr_session"
FILENAME = "coalescent_session.json"


def sha1_file(path: str) -> str:
    h = hashlib.sha1()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def json_default(o):
    """numpy scalars and arrays as plain JSON."""
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (set, tuple)):
        return list(o)
    raise TypeError(f"{type(o).__name__} is not JSON serialisable")


def json_clean(o):
    """``o`` as plain JSON data with every NaN and infinity turned into
    null.  Python's json module writes NaN as the bare token ``NaN``, which
    no browser parses: a link group whose region carries no equilibrium
    constant used to reach the page as unparsable text and the fit never
    reported complete.  Writers call this and then dump with
    ``allow_nan=False``, so nothing of the kind can leave the program."""
    if isinstance(o, dict):
        return {k: json_clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [json_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return json_clean(o.tolist())
    if isinstance(o, np.generic):
        o = o.item()
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def json_write(obj, fh, **kw):
    """json.dump of the cleaned object; NaN cannot get through."""
    json.dump(json_clean(obj), fh, allow_nan=False, default=json_default, **kw)


def workbook_reference(path: str) -> dict:
    path = os.path.abspath(path)
    return {"kind": "xlsx", "name": os.path.basename(path), "sha1": sha1_file(path),
            "path": path}


def csv_reference(paths, unit: str = "K") -> dict:
    paths = [os.path.abspath(p) for p in paths]
    return {"kind": "csv",
            "files": [{"name": os.path.basename(p), "sha1": sha1_file(p)} for p in paths],
            "unit": unit, "folder": os.path.dirname(paths[0]) if paths else None}


def build_session(spectra, preprocess, client, results, linked=()) -> dict:
    return {MARKER: 1, "app": APP_ID, "version": __version__,
            "saved": datetime.datetime.now().isoformat(timespec="seconds"),
            "spectra": spectra, "preprocess": preprocess, "client": client or {},
            "results": list(results or []), "linked": list(linked or [])}


def write_session(outdir: str, session: dict) -> str:
    path = os.path.join(outdir, FILENAME)
    with open(path, "w", encoding="utf-8") as fh:
        json_write(session, fh)
    return path


def keep_figure_box(folder: str, saved: str, box: dict) -> bool:
    """Put what the figure box of the page holds into the session file of
    ``folder``: the specification (``figspec``), the width chosen
    (``figwidth``) and the file name (``figname``).  Nothing else in the file
    changes.  Done only when that file is the session the page works on, the
    one written at ``saved`` (the time it carries): another session that
    happens to be in the folder is left alone.  Returns whether the file now
    holds the box."""
    if not folder or not saved:
        return False
    path = os.path.join(os.path.abspath(os.path.expanduser(str(folder))), FILENAME)
    try:
        with open(path, encoding="utf-8") as fh:
            sess = json.load(fh)
    except (OSError, ValueError):
        return False
    if not isinstance(sess, dict) or not (sess.get(MARKER) or sess.get("dnmr_session")) \
            or sess.get("saved") != saved:
        return False
    client = sess.get("client")
    if not isinstance(client, dict):
        client = {}
    new = {k: str(box[k]) for k in ("figspec", "figwidth", "figname")
           if isinstance(box, dict) and box.get(k) is not None}
    if all(client.get(k) == v for k, v in new.items()):
        return True
    client.update(new)
    sess["client"] = client
    # written beside the file, then put in its place: a session is never left half written
    tmp = path + ".tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            json_write(sess, fh)
        os.replace(tmp, path)
    except OSError:
        try:
            os.remove(tmp)
        except OSError:
            pass
        return False
    return True


def tkey(T) -> str:
    """How the page keys a spectrum: its temperature to three decimals."""
    return f"{float(T):.3f}"


def _find_below(root, name, depth=3):
    """The first file called ``name`` at most ``depth`` levels below ``root``;
    hidden folders, caches and the unpublished data folder are skipped."""
    if not root or not os.path.isdir(root):
        return None
    root = os.path.abspath(root)
    for dirpath, dirnames, filenames in os.walk(root):
        rel = os.path.relpath(dirpath, root)
        dirnames[:] = sorted(d for d in dirnames if not d.startswith((".", "_", "~"))
                             and d not in ("node_modules", "not_published"))
        if rel != "." and rel.count(os.sep) + 1 >= depth:
            dirnames[:] = []
        if name in filenames:
            return os.path.join(dirpath, name)
    return None


def resolve_source(src: str, search_dirs=()):
    """Find the spectra a configuration's ``excel`` entry names.

    Returns ("xlsx", path), ("csv", [paths]) or None.  ``src`` is a workbook,
    a folder of CSV files, a glob, or one file of a CSV series; a relative
    name is tried as given and then inside each of ``search_dirs``; a bare
    workbook name is finally looked up with Spotlight (macOS).
    """
    src = str(src)
    cands = [src] + [os.path.join(d, src) for d in search_dirs if d]

    def _csv_series(path):
        if os.path.isdir(path):
            paths = glob.glob(os.path.join(path, "*.csv")) + glob.glob(os.path.join(path, "*.txt"))
        elif any(ch in path for ch in "*?["):
            paths = glob.glob(path)
        else:
            stem = re.sub(r"[ _\-]*-?\d+(?:[.,]\d+)?\s*[KC]?$", "", os.path.splitext(path)[0])
            paths = glob.glob(stem + "*" + os.path.splitext(path)[1])
        paths = sorted(p for p in paths if os.path.isfile(p))
        return paths if len(paths) >= 2 else None

    csv_like = (os.path.isdir(src) or any(ch in src for ch in "*?[")
                or src.lower().endswith((".csv", ".txt")))
    for c in cands:
        if csv_like or os.path.isdir(c):
            paths = _csv_series(c)
            if paths:
                return "csv", paths
        elif os.path.isfile(c):
            return "xlsx", os.path.abspath(c)
    if not csv_like:
        # a few levels below each search folder: a tutorial's folder, a
        # results folder next to the examples
        for d in search_dirs:
            hit = _find_below(d, os.path.basename(src))
            if hit:
                return "xlsx", hit
        try:                                               # Spotlight, by name
            out = subprocess.run(["mdfind", "-name", os.path.basename(src)],
                                 capture_output=True, text=True, timeout=10).stdout.splitlines()
            hits = sorted(p for p in out if os.path.basename(p) == os.path.basename(src))
            if hits:
                return "xlsx", hits[0]
        except Exception:                                  # noqa: BLE001
            pass
    return None


def alignment_offsets(specs, ref_ppm: float, search_ppm: float = 0.05) -> dict:
    """The per-spectrum shifts that put the reference peak at ``ref_ppm``,
    as the page's manual offsets: what the command line's ``align_ppm`` does,
    expressed in the interface's terms."""
    out = {}
    for s in specs:
        m = np.abs(s.ppm - ref_ppm) <= search_ppm
        if m.sum() < 5:
            continue
        pk = float(s.ppm[m][np.argmax(s.intensity[m])])
        off = ref_ppm - pk                  # exact, as align_to_reference applies it
        if abs(off) >= 1e-9:
            out[tkey(s.temperature)] = off
    return out


def page_region(i: int, rc: dict, aligned: bool = False) -> dict:
    """A configuration's region in the form the page keeps regions in.
    ``aligned``: the spectra were aligned beforehand (align_ppm), so no rigid
    shift per spectrum is fitted unless the region says otherwise."""
    sites = []
    for s in rc["sites"]:
        cpl = s.get("couplings") or []
        cpl = [cpl] if np.isscalar(cpl) else list(cpl)
        sites.append({"label": s.get("label", f"S{len(sites)}"),
                      "shift_ppm": float(s["shift_ppm"]),
                      "multiplicity": str(s.get("multiplicity") or ""),
                      "couplings": ", ".join(f"{float(c):g}" for c in cpl),
                      "population": float(s.get("population", 1.0)),
                      "r2_scale": float(s.get("r2_scale", 1.0)),
                      "fit_dshift_dT": bool(s.get("fit_dshift_dT", False))})
    lo, hi = sorted(float(v) for v in rc["ppm_window"])
    return {"id": i, "name": rc.get("name", f"region {i}"), "lo": lo, "hi": hi,
            "windows": rc.get("ppm_windows") or None, "drawn": None,
            "population_model": rc.get("population_model", "equal"),
            "r2_mode": rc.get("r2_mode", "per_temperature"),
            "baseline_order": int(rc.get("baseline_order", 1)),
            "exchange_mode": rc.get("exchange_mode", "classical"),
            "j_mutual": rc.get("j_mutual"),
            "link": str(rc.get("link") or "").strip(),
            "processes": str(rc.get("processes") or "").strip(),
            "fit_shift_offset": bool(rc.get("fit_shift_offset", not aligned)),
            "killed": [], "killed_vh": [], "forced": [], "sites": sites}


def from_config(cfg: dict, source, units_name: str = "kcal", outdir=None,
                offsets=None, regions=None):
    """The three blocks of a session (spectra, preprocess, client) from a
    command-line configuration.  ``source`` is ("xlsx", path), ("csv", paths)
    or None when the data were not found (the page then asks for them)."""
    pp, tc = cfg["preprocess"], cfg["temperature"]
    sf = float(cfg["spectrometer_MHz"])
    rp = pp.get("reference_peak_ppm")
    rm = pp.get("reference_multiplicity")
    refs = []
    if rp:
        wins = [rp] if np.isscalar(rp[0]) else list(rp)
        mult = [rm] if isinstance(rm, str) or rm is None else list(rm)
        mult = list(mult) + [None] * (len(wins) - len(mult))
        refs = [{"lo": float(w[0]), "hi": float(w[1]), "mult": m or ""}
                for w, m in zip(wins, mult)]
    nw = pp.get("noise_window_ppm")
    noise = [float(nw[0]), float(nw[1])] if nw else [None, None]
    offsets = dict(offsets or {})
    pre = {"spectrometer_MHz": sf, "normalise": pp.get("normalise") or "",
           "baseline_als": bool(pp.get("baseline_als")), "offsets_ppm": offsets,
           "references": refs, "noise_window_ppm": noise}
    te = cfg.get("temperature_error") or {}
    regions = regions if regions is not None else cfg["regions"]
    aligned = pp.get("align_ppm") not in (None, "")
    client = {"sf": sf, "tunit": tc.get("unit", "K"), "norm": pp.get("normalise") or "",
              "als": bool(pp.get("baseline_als")), "noise": noise, "offsets": offsets,
              "refs": refs,
              "regions": [page_region(i, rc, aligned) for i, rc in enumerate(regions, start=1)],
              "tr": float(te.get("random_K") or 0), "ts": float(te.get("systematic_K") or 0),
              "units": units_name, "eyW": "global"}
    if outdir:
        client["outdir"] = os.path.abspath(outdir)
    name = os.path.basename(str(cfg["excel"]).rstrip("/"))
    if source is None:
        spectra = ({"kind": "csv", "files": [], "unit": tc.get("unit", "K"), "folder": None}
                   if name.lower().endswith((".csv", ".txt")) or "*" in name
                   else {"kind": "xlsx", "name": name, "sha1": None, "path": None})
    elif source[0] == "csv":
        spectra = csv_reference(source[1], tc.get("unit", "K"))
    else:
        spectra = workbook_reference(source[1])
    return spectra, pre, client
