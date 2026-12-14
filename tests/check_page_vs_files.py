#!/usr/bin/env python3
"""Every number the page shows against the files that save writes.

    python coalescent.py --no-browser --port 8766        # in another terminal
    python tests/check_page_vs_files.py --port 8766 [--cli DIR] [--out DIR]

Needs Google Chrome and the selenium package.  For each example configuration
the page is set up through /api/config exactly as the file picker does it,
fitted and saved; the boxes and the error-budget tables of every region and
link group are read off the page and compared with the *_results.json that
save wrote -- the values of the line in use, every budget row and the
combined row, to the decimals the page shows.  The same is repeated after the
thermocouple inputs change, with the unweighted and the weighted line chosen,
with a point killed on the Eyring plot, after a refit with that point killed
(the lineshape fit must apply again), after reviving it (it must not), and,
where there is one, with a point killed on the van 't Hoff plot and after a
refit.  With --cli, the command-line results of the same
configurations (coalescent.py fit, one folder per configuration named after
it) are compared with the page's first save as well.  Exit status 1 on any
disagreement.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import tempfile
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EX = os.path.join(ROOT, "examples")
BASE = "http://127.0.0.1:8766"

CONFIGS = [  # (config, link group for a copy with its regions linked, units)
    ("config_dmf.json", None, None),
    ("config_conformers.json", None, None),
    ("config_conformers.json", "ring", None),
    ("config_synthetic.json", None, "kJ"),
]


def post(path, body):
    req = urllib.request.Request(BASE + path, data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"}, method="POST")
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.loads(r.read())


def config_session(name, link=None, units=None):
    with open(os.path.join(EX, name)) as fh:
        text = fh.read()
    j = post("/api/config", {"name": name, "text": text})
    if j.get("needs_files"):
        raise SystemExit(f"{name}: data not found: {j.get('names')}")
    sess = j["session"]
    if link:
        for r in sess["client"]["regions"]:
            r["link"] = link
    if units:
        sess["client"]["units"] = units
    return sess


def wait(driver, script, timeout=240):
    t0 = time.time()
    while time.time() - t0 < timeout:
        if driver.execute_script(script):
            return
        time.sleep(0.3)
    try:
        print("  page:", driver.execute_script(
            "return {fit: document.getElementById('fitstatus').textContent,"
            " toast: document.getElementById('toast').textContent,"
            " save: document.getElementById('saveout').textContent}"))
        for e in driver.get_log("browser")[-10:]:
            print("  console:", e.get("level"), str(e.get("message"))[:300])
    except Exception:                                           # noqa: BLE001
        pass
    raise SystemExit("timed out waiting for: " + script)


def open_session(driver, sess):
    driver.execute_script("document.getElementById('toast').textContent = '';"
                          "document.getElementById('fitstatus').textContent = '';"
                          "loadSession(arguments[0])", sess)
    wait(driver, "return typeof S !== 'undefined' && S.regions.length > 0"
                 " && S.preDirty === false"
                 " && /Session restored|Set up from/.test(document.getElementById('toast').textContent)")
    time.sleep(0.5)
    driver.execute_script("document.getElementById('btn-fit').click()")
    wait(driver, "return /Fit complete/.test(document.getElementById('fitstatus').textContent)")
    time.sleep(1.0)


def save(driver, outdir):
    os.makedirs(outdir, exist_ok=True)
    driver.execute_script("document.getElementById('saveout').textContent = '';"
                          "document.getElementById('outdir').value = arguments[0];"
                          "document.getElementById('btn-save').click()", outdir)
    wait(driver, "return /^Saved/.test(document.getElementById('saveout').textContent)", 180)


GRAB = r"""
const txt = e => e.textContent.replace(/ /g, ' ').replace(/\s+/g, ' ').trim();
const tiles = host => host ? [...host.querySelectorAll('.stat')].map(st => {
  const parts = txt(st.querySelector('.v')).split('±');
  return {label: txt(st.querySelector('.l')), value: parts[0].trim().split(' ')[0],
          err: parts.length > 1 ? parts[1].trim().split(' ')[0] : null}; }) : null;
const budget = host => { if (!host) return null; const t = host.querySelector('table'); if (!t) return null;
  return [...t.querySelectorAll('tr')].slice(1).map(tr => [...tr.querySelectorAll('td')].map(txt))
    .map(c => ({source: c[0], dH: c[1], dS: c[2], dG: c[3]})); };
return [...document.querySelectorAll('#respanels .card')].map(card => {
  const h3 = card.querySelector('h3'); if (!h3) return null;
  const q = p => card.querySelector(`[id^="${p}"]`);
  return {heading: txt(h3), eyring: tiles(q('statrow')), vh: tiles(q('vhrow')),
          budget_ey: budget(q('budgetey')), budget_vh: budget(q('budgetvh'))}; }).filter(Boolean);
"""
TABS = "return [...document.querySelectorAll('#restabs button')].length"


def show_tab(driver, i):
    """The results panel shows one tab at a time (a region, a group, the
    text report); the budgets of a tab are rendered when it is shown."""
    driver.execute_script("const b = document.querySelectorAll('#restabs button')[arguments[0]];"
                          "if (b) b.click()", i)
    time.sleep(0.5)


def read_page(driver):
    """Every card of every results tab, then back to the first tab."""
    n = driver.execute_script(TABS)
    cards = []
    for i in range(max(n, 1)):
        if n:
            show_tab(driver, i)
        for c in driver.execute_script(GRAB):
            if not any(o["heading"] == c["heading"] for o in cards):
                cards.append(c)
    if n:
        show_tab(driver, 0)
    return cards


# ---- comparison ---------------------------------------------------------
class Report:
    def __init__(self):
        self.bad, self.n = [], 0

    def check(self, where, shown, value):
        """`shown` as printed on the page, `value` from the file."""
        self.n += 1
        s = str(shown).replace("−", "-")
        m = re.match(r"^-?\d+(?:\.(\d+))?$", s)
        if not m or value is None:
            self.bad.append(f"{where}: page shows {shown!r}, file has {value!r}")
            return
        dp = len(m.group(1) or "")
        p = float(s)
        tol = 0.5 * 10 ** -dp + 1e-9
        ok = abs(p - value) <= tol or (abs(p) == 10 ** -dp and abs(value) < 10 ** -dp)
        if not ok:
            self.bad.append(f"{where}: page {p} vs file {value:.6g}")

    def same(self, where, a, b):
        self.n += 1
        if a != b:
            self.bad.append(f"{where}: page {a!r} vs file {b!r}")


def compare_tiles(rep, where, tiles, vals, keys):
    """keys: tile label -> (value key, error key) in the file's dict."""
    if tiles is None or vals is None:
        rep.bad.append(f"{where}: missing on the page or in the file ({tiles is None}, {vals is None})")
        return
    by = {t["label"]: t for t in tiles}
    for label, (kv, ke) in keys.items():
        t = by.get(label)
        if not t:
            rep.bad.append(f"{where}: no box {label!r} on the page")
            continue
        rep.check(f"{where} {label}", t["value"], vals.get(kv))
        if ke:
            rep.check(f"{where} {label} error", t["err"], vals.get(ke))


def compare_budget(rep, where, rows, budget):
    if rows is None and budget is None:
        return
    if rows is None or budget is None:
        rep.bad.append(f"{where}: budget on the page {rows is not None}, in the file {budget is not None}")
        return
    frows = budget["rows"] + [budget["combined"]]
    if len(rows) != len(frows):
        rep.bad.append(f"{where}: {len(rows)} rows on the page, {len(frows)} in the file: "
                       f"{[r['source'] for r in rows]} vs {[r['source'] for r in frows]}")
        return
    for pr, fr in zip(rows, frows):
        rep.same(f"{where} label", pr["source"], fr["source"])
        rep.check(f"{where} [{fr['source']}] dH", pr["dH"], fr["dH"])
        rep.check(f"{where} [{fr['source']}] dS", pr["dS"], fr["dS"])
        rep.check(f"{where} [{fr['source']}] dG", pr["dG"], fr["dG_298"])


EY_KEYS = {"ΔG‡ (298.15 K)": ("dG_298", "dG_298_err"), "ΔH‡": ("dH", "dH_err"),
           "ΔS‡": ("dS", "dS_err")}
VH_KEYS = {"ΔG° (298.15 K)": ("dG0_298", "dG0_298_err"), "ΔH°": ("dH0", "dH0_err"),
           "ΔS°": ("dS0", "dS0_err")}
GVH_KEYS = {"ΔG° (298.15 K)": ("dG_298", "dG_298_err"), "ΔH°": ("dH", "dH_err"),
            "ΔS°": ("dS", "dS_err")}


def fname(region):
    return region.replace("/", "-").replace(" ", "_")


def compare_save(rep, tag, cards, outdir, regions, groups):
    for reg in regions:
        path = os.path.join(outdir, fname(reg) + "_results.json")
        if not os.path.exists(path):
            rep.bad.append(f"{tag} {reg}: no {os.path.basename(path)} written")
            continue
        with open(path) as fh:
            j = json.load(fh)
        card = next((c for c in cards if c["heading"].startswith(reg)), None)
        if card is None:
            rep.bad.append(f"{tag} {reg}: no card on the page (have {[c['heading'] for c in cards]})")
            continue
        w = f"{tag} {reg}"
        compare_tiles(rep, w + " Eyring", card["eyring"], j.get("eyring_line"), EY_KEYS)
        compare_budget(rep, w + " Eyring budget", card["budget_ey"], (j.get("error_budget") or {}).get("eyring"))
        if j.get("vant_hoff_line"):
            compare_tiles(rep, w + " van 't Hoff", card["vh"], j["vant_hoff_line"], VH_KEYS)
        compare_budget(rep, w + " van 't Hoff budget", card["budget_vh"], (j.get("error_budget") or {}).get("vant_hoff"))
    for g in groups:
        path = os.path.join(outdir, "group_" + fname(g) + "_results.json")
        if not os.path.exists(path):
            rep.bad.append(f"{tag} group {g}: no {os.path.basename(path)} written")
            continue
        with open(path) as fh:
            j = json.load(fh)
        card = next((c for c in cards if c["heading"].startswith("group " + g)), None)
        if card is None:
            rep.bad.append(f"{tag} group {g}: no card on the page")
            continue
        w = f"{tag} group {g}"
        compare_tiles(rep, w + " Eyring", card["eyring"], j.get("eyring"), EY_KEYS)
        compare_budget(rep, w + " Eyring budget", card["budget_ey"], (j.get("error_budget") or {}).get("eyring"))
        if j.get("vant_hoff"):
            compare_tiles(rep, w + " van 't Hoff", card["vh"], j["vant_hoff"], GVH_KEYS)
        compare_budget(rep, w + " van 't Hoff budget", card["budget_vh"], (j.get("error_budget") or {}).get("vant_hoff"))


def compare_cli(rep, tag, cli_dir, page_dir, regions):
    """The command line's results JSON against the page's first save."""
    def walk(where, a, b):
        if isinstance(a, dict) and isinstance(b, dict):
            for k in a:
                if k in b:
                    walk(f"{where}.{k}", a[k], b[k])
        elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
            for i, (x, y) in enumerate(zip(a, b)):
                walk(f"{where}[{i}]", x, y)
        elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
            rep.n += 1
            if abs(a - b) > 1e-6 * max(1.0, abs(a), abs(b)):
                rep.bad.append(f"{where}: command line {a:.8g}, page save {b:.8g}")
        elif isinstance(a, str) and isinstance(b, str):
            rep.same(where, b, a)
    for reg in regions:
        pa = os.path.join(cli_dir, fname(reg) + "_results.json")
        pb = os.path.join(page_dir, fname(reg) + "_results.json")
        if not os.path.exists(pa):
            rep.bad.append(f"{tag} {reg}: no command-line results at {pa}")
            continue
        with open(pa) as fa, open(pb) as fb:
            a, b = json.load(fa), json.load(fb)
        for key in ("global", "eyring_line", "vant_hoff", "vant_hoff_line", "reverse_step", "error_budget"):
            walk(f"{tag} {reg} cli {key}", a.get(key), b.get(key))


# ---- scenarios -------------------------------------------------------------
def scenario(driver, which):
    js = {
        "thermo": "document.getElementById('tr').value = '0.3'; document.getElementById('ts').value = '2';"
                  "['tr', 'ts'].forEach(id => document.getElementById(id).dispatchEvent(new Event('change')));",
        "ols": "document.querySelector('button.eyw[data-eyw=\"ols\"]').click();",
        "weighted": "document.querySelector('button.eyw[data-eyw=\"weighted\"]').click();",
        "global": "document.querySelector('button.eyw[data-eyw=\"global\"]').click();",
        "kill": "const r = S.results[0]; const on = r.T.map((_, i) => i).filter(i => r.used[i]);"
                "window._auditKill = on[Math.floor(on.length / 2)]; togglePoint(0, window._auditKill);",
        # the same point again: after a refit it is killed in the fit, and
        # this puts it back on the line, which the fit then no longer describes
        "revive": "togglePoint(0, window._auditKill);",
        # the first region whose populations were fitted (region_A of the
        # synthetic example has none)
        "killvh": "const ri = S.results.findIndex(x => (x.vant_hoff || []).length && x.vant_hoff[0].lnK);"
                  "const r = S.results[ri], v = r.vant_hoff[0];"
                  "const on = r.T.map((_, i) => i).filter(i => isFinite(v.lnK[i]) && (v.used || r.used)[i]);"
                  "toggleVHPoint(ri, on[Math.floor(on.length / 2)]);",
    }[which]
    if driver.execute_script(TABS):
        show_tab(driver, 0)
    driver.execute_script(js)
    time.sleep(0.8)


def refit(driver):
    """Fit all regions again with the page's current kills."""
    driver.execute_script("document.getElementById('fitstatus').textContent = '';"
                          "document.getElementById('btn-fit').click()")
    wait(driver, "return /Fit complete/.test(document.getElementById('fitstatus').textContent)", 900)
    time.sleep(1.0)


# what the line of the first region must be after each step: the lineshape
# fit applies exactly when the points shown are the points it was made with
EXPECT = {"as fitted": "lineshape fit", "thermo": "lineshape fit", "ols": "unweighted line",
          "weighted": "weighted line", "global": "lineshape fit", "kill": "unweighted line",
          "refit": "lineshape fit", "revive": "unweighted line", "refit again": "lineshape fit"}


def check_line(rep, tag, step, outdir, region):
    path = os.path.join(outdir, fname(region) + "_results.json")
    if step not in EXPECT or not os.path.exists(path):
        return
    with open(path) as fh:
        choice = (json.load(fh).get("eyring_line") or {}).get("choice")
    rep.same(f"{tag} line of {region}", EXPECT[step], choice)


def main(argv=None):
    global BASE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8766)
    ap.add_argument("--cli", help="folder holding one command-line results folder per configuration")
    ap.add_argument("--out", help="where the page saves (default: a temporary folder)")
    ap.add_argument("--only", help="run only the configurations whose name contains this")
    a = ap.parse_args(argv)
    BASE = f"http://127.0.0.1:{a.port}"
    out = a.out or tempfile.mkdtemp(prefix="coalescent_check_")
    from selenium import webdriver
    from selenium.webdriver.chrome.options import Options
    opts = Options()
    for flag in ("--headless=new", "--window-size=1440,1000", "--force-device-scale-factor=1"):
        opts.add_argument(flag)
    opts.set_capability("goog:loggingPrefs", {"browser": "ALL"})
    driver = webdriver.Chrome(options=opts)
    rep = Report()
    try:
        driver.get(BASE + "/")
        time.sleep(1.0)
        for cfg, link, units in CONFIGS:
            stem = cfg.replace("config_", "").replace(".json", "") + (f"_linked_{link}" if link else "")
            if a.only and a.only not in stem:
                continue
            sess = config_session(cfg, link, units)
            regions = [r["name"] for r in sess["client"]["regions"]]
            groups = [link] if link and len(regions) >= 2 else []
            print(f"{stem}: regions {regions}" + (f", group {groups}" if groups else ""))
            open_session(driver, sess)
            scenario(driver, "global")
            steps = ["as fitted", "thermo", "ols", "weighted", "global", "kill", "refit", "revive"]
            if "synthetic" in cfg:
                steps += ["killvh", "refit again"]
            for step in steps:
                if step.startswith("refit"):
                    refit(driver)
                elif step != "as fitted":
                    scenario(driver, step)
                d = os.path.join(out, stem, step.replace(" ", "_"))
                save(driver, d)
                cards = read_page(driver)
                n0 = len(rep.bad)
                compare_save(rep, f"{stem}/{step}", cards, d, regions, groups)
                check_line(rep, f"{stem}/{step}", step, d, regions[0])
                if step == "as fitted" and a.cli and not link:
                    compare_cli(rep, f"{stem}", os.path.join(a.cli, stem), d, regions)
                print(f"  {step:<10} {len(rep.bad) - n0} disagreement(s)")
            driver.execute_script("document.getElementById('tr').value = '0.5'; document.getElementById('ts').value = '1';")
    finally:
        driver.quit()
    print(f"\n{rep.n} numbers compared, {len(rep.bad)} disagreement(s); saves in {out}")
    for b in rep.bad:
        print("  ", b)
    return 1 if rep.bad else 0


if __name__ == "__main__":
    sys.exit(main())
