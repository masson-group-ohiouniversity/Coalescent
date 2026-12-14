#!/usr/bin/env python3
"""Screenshots for the tutorials, taken in headless Chrome.

    python coalescent.py --no-browser --port 8766          # in another terminal
    python tools/make_tutorial_figures.py [--port 8766] [--only 01]

Needs Google Chrome and the selenium package (see tools/make_screenshots.py,
whose helpers this reuses).  Each tutorial is driven through the page exactly
as its text tells the reader to do it -- the workbook loaded alone first,
then the configuration applied, the fit, the results -- and photographed at
each step into tutorials/img/.  Rerun after a change to the interface.
"""
from __future__ import annotations

import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import make_screenshots as ms                                   # noqa: E402
from selenium.webdriver.common.by import By                    # noqa: E402

TUT = os.path.join(ROOT, "tutorials")
ms.OUT = os.path.join(TUT, "img")


def shot(driver, name, element=None, crop_h=None, keep_bottom=None):
    """A screenshot of the window or of one element, hidden toast; keep_bottom
    keeps only the lowest that many (2x) pixels of a tall element."""
    driver.execute_script("document.getElementById('toast').hidden = true")
    time.sleep(0.3)
    png = element.screenshot_as_png if element is not None else driver.get_screenshot_as_png()
    if keep_bottom:
        import io
        from PIL import Image
        im = Image.open(io.BytesIO(png))
        im = im.crop((0, max(0, im.height - keep_bottom), im.width, im.height))
        buf = io.BytesIO()
        im.save(buf, format="PNG")
        png = buf.getvalue()
    ms.save(png, name, crop_h=crop_h)


def results_folder(stem):
    """Where a tutorial's save goes: the app's default folder, under the
    reader's home, so the screenshot shows the path a reader will see; an
    existing folder of that name is left alone and a numbered one used."""
    base = os.path.expanduser(os.path.join("~", "Coalescent_results"))
    cand, n = os.path.join(base, stem), 1
    while os.path.exists(cand):
        n += 1
        cand = os.path.join(base, f"{stem}_{n}")
    return cand


def open_only(driver, n):
    """Open step n of the sidebar and close the others, so an element shot of
    the step shows what the reader will see.  The window is made tall first:
    an element taller than the viewport is cut at its bottom edge."""
    driver.set_window_size(1440, 2200)
    time.sleep(0.4)
    driver.execute_script(
        "for (let i = 1; i <= 4; i++) { const d = document.getElementById('sec' + i);"
        " if (d) d.open = (i === arguments[0]); }"
        "document.getElementById('sec' + arguments[0]).scrollIntoView({block:'start'});"
        "window.scrollBy(0, -70)", n)
    time.sleep(0.5)


def load_workbook_alone(driver, name):
    """The workbook through the page's own loader, as the reader does it."""
    driver.execute_script(
        "document.getElementById('toast').textContent = '';"
        "fetch('/tutorials/' + arguments[0]).then(r => r.arrayBuffer())"
        ".then(b => loadWorkbook(b, arguments[0]))", name)
    ms.wait(driver, "return typeof S !== 'undefined' && S.traces.length > 0"
                    " && !/reading/.test(document.getElementById('filechip').textContent)")
    time.sleep(1.0)


def apply_config(driver, name):
    """The configuration through /api/config, as the picker does it."""
    with open(os.path.join(TUT, name)) as fh:
        text = fh.read()
    j = ms.post("/api/config", {"name": name, "text": text})
    if j.get("needs_files"):
        raise SystemExit(f"{name}: spectra not found: {j.get('names')}")
    driver.execute_script("document.getElementById('toast').textContent = '';"
                          "loadSession(arguments[0])", j["session"])
    ms.wait(driver, "return typeof S !== 'undefined' && S.regions.length > 0"
                    " && S.preDirty === false"
                    " && /Set up from/.test(document.getElementById('toast').textContent)")
    time.sleep(0.8)


def fit(driver, timeout=900):
    driver.execute_script("document.getElementById('fitstatus').textContent = '';"
                          "document.getElementById('btn-fit').click()")
    ms.wait(driver, "return /Fit complete/.test(document.getElementById('fitstatus').textContent)", timeout)
    time.sleep(1.5)


def tutorial_01(driver):
    print("tutorial 1: two singlets, one barrier")
    driver.set_window_size(1440, 900)
    driver.get(ms.BASE + "/")
    ms.wait(driver, "return typeof loadSession === 'function'")
    time.sleep(0.5)
    shot(driver, "t01_01_start.png")

    load_workbook_alone(driver, "tutorial_01.xlsx")
    driver.execute_script("document.getElementById('tempdet').open = true; window.scrollTo(0, 0)")
    time.sleep(0.5)
    shot(driver, "t01_02_loaded.png")

    apply_config(driver, "tutorial_01.json")
    open_only(driver, 2)
    shot(driver, "t01_03_preprocessing.png", driver.find_element(By.ID, "sec2"))
    open_only(driver, 3)
    shot(driver, "t01_04_region.png", driver.find_element(By.ID, "sec3"))
    driver.set_window_size(1440, 900)
    driver.execute_script("document.getElementById('zoomregion').click(); window.scrollTo(0, 0)")
    time.sleep(1.5)
    shot(driver, "t01_05_zoom.png")

    fit(driver)
    driver.set_window_size(1440, 900)
    driver.execute_script("window.scrollTo(0, 0)")
    time.sleep(0.8)
    shot(driver, "t01_06_fitted.png")
    driver.set_window_size(1440, 1700)
    time.sleep(0.8)
    shot(driver, "t01_08_results.png", ms.card(driver, "NCH3 rotation"))
    shot(driver, "t01_09_eyring.png", ms.card(driver, "Eyring plot"))
    shot(driver, "t01_10_panels.png", ms.card(driver, "Fits at each temperature"), crop_h=1390)

    # the save, into the folder a reader would use
    out = results_folder("tutorial_01")
    driver.execute_script("document.getElementById('outdir').value = arguments[0];"
                          "document.getElementById('saveout').textContent = '';"
                          "document.getElementById('btn-save').click()",
                          out.replace(os.path.expanduser("~"), "~", 1))
    ms.wait(driver, "return /^Saved/.test(document.getElementById('saveout').textContent)", 180)
    open_only(driver, 3)
    shot(driver, "t01_11_saved.png", driver.find_element(By.ID, "sec3"), keep_bottom=1000)
    print("  saved files:", sorted(os.listdir(out)), "in", out)

    # the publication stack of step 4
    driver.execute_script(
        "document.getElementById('figspec').value = '1: 350, 390, 400, 410, 420, 440';"
        "document.getElementById('figout').textContent = '';"
        "document.getElementById('btn-figure').click()")
    ms.wait(driver, "return !document.getElementById('figpreview').hidden", 120)
    time.sleep(1.0)
    open_only(driver, 4)
    shot(driver, "t01_12_figure.png", driver.find_element(By.ID, "sec4"))




# ---------------------------------------------------------------- shared helpers
def config_text(name, **changes):
    """The tutorial's configuration, optionally with top-level keys replaced
    (a variant the tutorial discusses); regions may be patched through
    ``regions=[{...}, ...]`` merged index by index."""
    import json
    with open(os.path.join(TUT, name)) as fh:
        cfg = json.load(fh)
    regions = changes.pop("regions", None)
    for k, v in changes.items():
        if isinstance(v, dict) and isinstance(cfg.get(k), dict):
            cfg[k] = {**cfg[k], **v}
            cfg[k] = {kk: vv for kk, vv in cfg[k].items() if vv is not None}
        else:
            cfg[k] = v
    if regions:
        for rc, patch in zip(cfg["regions"], regions):
            rc.update(patch or {})
    return json.dumps(cfg, indent=2)


def apply_text(driver, name, text):
    j = ms.post("/api/config", {"name": name, "text": text})
    if j.get("needs_files"):
        raise SystemExit(f"{name}: spectra not found: {j.get('names')}")
    driver.execute_script("document.getElementById('toast').textContent = '';"
                          "loadSession(arguments[0])", j["session"])
    ms.wait(driver, "return typeof S !== 'undefined' && S.regions.length > 0"
                    " && S.preDirty === false"
                    " && /Set up from/.test(document.getElementById('toast').textContent)")
    time.sleep(0.8)


def show_tab(driver, text):
    """The results tab whose label contains ``text``."""
    ok = driver.execute_script(
        "for (const b of document.querySelectorAll('#restabs button'))"
        "  if (b.textContent.trim().includes(arguments[0])) { b.click(); return true; }"
        "return false;", text)
    if not ok:
        raise SystemExit(f"no results tab containing {text!r}")
    time.sleep(1.2)


def numbers(driver, label):
    """The page's headline numbers (kJ/mol, J/mol/K), for the log and the
    cross-check with the command line."""
    vals = driver.execute_script(
        "return S.results.map(r => ({region: r.region, dH: r.eyring_global.dH,"
        " dS: r.eyring_global.dS, dG: r.eyring_global.dG_298}))")
    for v in vals:
        print(f"  [{label}] {v['region']}: dH {v['dH']:.3f} kJ  dS {v['dS']:.3f} J  dG298 {v['dG']:.3f} kJ")


def results_shot(driver, heading, name, crop_h=None):
    driver.set_window_size(1440, 1700)
    # a panel with many plots (16 temperatures, two processes) is still being
    # drawn when the fit reports complete: wait for the card to exist
    t0 = time.time()
    while time.time() - t0 < 120:
        if driver.execute_script(
                "return [...document.querySelectorAll('#respanels .card h3')]"
                ".some(h => h.textContent.trim().startsWith(arguments[0]))", heading):
            break
        time.sleep(0.5)
    time.sleep(0.6)
    shot(driver, name, ms.card(driver, heading), crop_h=crop_h)


def stack_shot(driver, name, zoom=False):
    driver.set_window_size(1440, 900)
    driver.execute_script(
        "for (let i = 1; i <= 4; i++) document.getElementById('sec' + i).open = (i === 3);"
        + ("document.getElementById('zoomregion').click();" if zoom else
           "const z = document.getElementById('zoomreset'); if (z) z.click();")
        + "window.scrollTo(0, 0)")
    time.sleep(1.5)
    shot(driver, name)


def start(driver):
    driver.set_window_size(1440, 900)
    driver.get(ms.BASE + "/")
    ms.wait(driver, "return typeof loadSession === 'function'")
    time.sleep(0.5)


# ---------------------------------------------------------------- tutorial 2
def tutorial_02(driver):
    print("tutorial 2: preprocessing and the intrinsic linewidth")
    start(driver)
    # A: the naive set-up the JSON carries
    apply_text(driver, "tutorial_02.json", config_text("tutorial_02.json"))
    open_only(driver, 2)
    shot(driver, "t02_01_preprocessing_naive.png", driver.find_element(By.ID, "sec2"))
    open_only(driver, 3)
    shot(driver, "t02_02_region_naive.png", driver.find_element(By.ID, "sec3"))
    fit(driver); numbers(driver, "A naive")
    results_shot(driver, "NCH3 rotation", "t02_03_results_naive.png")
    results_shot(driver, "Fits at each temperature", "t02_04_panels_naive.png", crop_h=1390)
    # B: + a signal-free window for the noise
    apply_text(driver, "tutorial_02.json",
               config_text("tutorial_02.json", preprocess={"noise_window_ppm": [5.50, 7.00]}))
    fit(driver); numbers(driver, "B noise window")
    results_shot(driver, "NCH3 rotation", "t02_05_results_noise.png")
    # C: + the formyl CH as reference for 1/T2
    apply_text(driver, "tutorial_02.json",
               config_text("tutorial_02.json",
                           preprocess={"noise_window_ppm": [5.50, 7.00],
                                       "reference_peak_ppm": [7.88, 8.02]},
                           regions=[{"r2_mode": "reference_scaled"}]))
    open_only(driver, 2)
    shot(driver, "t02_06_preprocessing_reference.png", driver.find_element(By.ID, "sec2"))
    fit(driver); numbers(driver, "C reference")
    results_shot(driver, "NCH3 rotation", "t02_07_results_reference.png")
    # D: + alignment on the formyl CH (tutorial 1's set-up)
    apply_text(driver, "tutorial_02.json",
               config_text("tutorial_02.json",
                           preprocess={"noise_window_ppm": [5.50, 7.00],
                                       "reference_peak_ppm": [7.88, 8.02],
                                       "align_ppm": 7.95, "align_search_ppm": 0.05},
                           regions=[{"r2_mode": "reference_scaled"}]))
    fit(driver); numbers(driver, "D aligned")
    results_shot(driver, "NCH3 rotation", "t02_08_results_aligned.png")
    # E: the reference width imposed as is, no scale factor
    apply_text(driver, "tutorial_02.json",
               config_text("tutorial_02.json",
                           preprocess={"noise_window_ppm": [5.50, 7.00],
                                       "reference_peak_ppm": [7.88, 8.02],
                                       "align_ppm": 7.95, "align_search_ppm": 0.05},
                           regions=[{"r2_mode": "reference"}]))
    fit(driver); numbers(driver, "E reference unscaled")
    results_shot(driver, "NCH3 rotation", "t02_09_results_reference_unscaled.png")


# ---------------------------------------------------------------- tutorial 3
def tutorial_03(driver):
    print("tutorial 3: coupled multiplets and link groups")
    start(driver)
    apply_text(driver, "tutorial_03.json", config_text("tutorial_03.json"))
    stack_shot(driver, "t03_01_stack.png")
    open_only(driver, 3)
    shot(driver, "t03_02_regions.png", driver.find_element(By.ID, "sec3"))
    fit(driver); numbers(driver, "linked")
    show_tab(driver, "singlets")
    results_shot(driver, "singlets 4.2-3.6", "t03_03_singlets_results.png")
    show_tab(driver, "doublets")
    results_shot(driver, "doublets 1.4-1.3", "t03_04_doublets_results.png")
    results_shot(driver, "Fits at each temperature", "t03_05_doublets_panels.png", crop_h=1390)
    show_tab(driver, "ring")
    results_shot(driver, "group ring", "t03_06_group.png")
    results_shot(driver, "Eyring plot", "t03_07_group_eyring.png")


# ---------------------------------------------------------------- tutorial 4
def tutorial_04(driver):
    print("tutorial 4: uneven populations")
    start(driver)
    apply_text(driver, "tutorial_04.json", config_text("tutorial_04.json"))
    stack_shot(driver, "t04_01_stack.png")
    open_only(driver, 3)
    shot(driver, "t04_02_regions.png", driver.find_element(By.ID, "sec3"))
    fit(driver); numbers(driver, "synthetic")
    show_tab(driver, "region_B")
    results_shot(driver, "region_B", "t04_03_results.png")
    results_shot(driver, "van 't Hoff plot", "t04_04_vanthoff.png")
    results_shot(driver, "Eyring plot", "t04_05_eyring.png")
    results_shot(driver, "Fits at each temperature", "t04_06_panels.png", crop_h=1390)
    show_tab(driver, "region_A")
    results_shot(driver, "region_A", "t04_07_region_a_results.png")


# ---------------------------------------------------------------- tutorial 5
def tutorial_05(driver):
    print("tutorial 5: mutual exchange")
    start(driver)
    apply_text(driver, "tutorial_05.json", config_text("tutorial_05.json"))
    stack_shot(driver, "t05_01_stack.png")
    open_only(driver, 3)
    shot(driver, "t05_02_regions.png", driver.find_element(By.ID, "sec3"))
    fit(driver); numbers(driver, "mutual")
    show_tab(driver, "CH2")
    results_shot(driver, "CH2 Ha/Hb", "t05_03_ab_results.png")
    results_shot(driver, "Fits at each temperature", "t05_04_ab_panels.png", crop_h=1390)
    show_tab(driver, "methyls")
    results_shot(driver, "methyls", "t05_05_me_results.png")
    # (the same pair as two doublets in ordinary exchange is shown from the test
    # script's numbers: that fit cannot describe the hot spectra and runs long)


# ---------------------------------------------------------------- tutorial 6
def tutorial_06(driver):
    print("tutorial 6: two processes in one region")
    start(driver)
    apply_text(driver, "tutorial_06.json", config_text("tutorial_06.json"))
    stack_shot(driver, "t06_01_stack.png", zoom=True)
    open_only(driver, 3)
    shot(driver, "t06_02_region.png", driver.find_element(By.ID, "sec3"))
    fit(driver); numbers(driver, "two processes")
    results_shot(driver, "four singlets", "t06_03_results.png")
    results_shot(driver, "Eyring plot", "t06_04_eyring.png")
    results_shot(driver, "Process 2", "t06_05_process2.png")
    results_shot(driver, "Fits at each temperature", "t06_06_panels.png", crop_h=1390)
    results_shot(driver, "Rate constants", "t06_07_rates.png")


# ---------------------------------------------------------------- tutorial 7
def tutorial_07(driver):
    print("tutorial 7: defending the numbers")
    start(driver)
    apply_text(driver, "tutorial_07.json", config_text("tutorial_07.json"))
    fit(driver); numbers(driver, "conformers")
    show_tab(driver, "singlets")
    results_shot(driver, "singlets 4.2-3.6", "t07_01_results.png")
    # the thermocouple inputs, live in the budget
    driver.execute_script("document.getElementById('tr').value = '0.2'; document.getElementById('ts').value = '2';"
                          "['tr', 'ts'].forEach(id => document.getElementById(id).dispatchEvent(new Event('change')));")
    time.sleep(1.0)
    results_shot(driver, "singlets 4.2-3.6", "t07_02_results_thermo.png")
    driver.execute_script("document.getElementById('tr').value = '0.5'; document.getElementById('ts').value = '1';"
                          "['tr', 'ts'].forEach(id => document.getElementById(id).dispatchEvent(new Event('change')));")
    time.sleep(1.0)
    # the three lines
    results_shot(driver, "Eyring plot", "t07_03_eyring_global.png")
    driver.execute_script("document.querySelector('button.eyw[data-eyw=\"ols\"]').click()")
    time.sleep(1.0)
    results_shot(driver, "singlets 4.2-3.6", "t07_04_results_unweighted.png")
    results_shot(driver, "Eyring plot", "t07_05_eyring_unweighted.png")
    driver.execute_script("document.querySelector('button.eyw[data-eyw=\"weighted\"]').click()")
    time.sleep(1.0)
    results_shot(driver, "Eyring plot", "t07_06_eyring_weighted.png")
    driver.execute_script("document.querySelector('button.eyw[data-eyw=\"global\"]').click()")
    time.sleep(1.0)
    # a killed point
    idx = driver.execute_script("const r = S.results[0]; return r.T.map((_, i) => i).filter(i => r.used[i])[0]")
    driver.execute_script("togglePoint(0, arguments[0])", idx)
    time.sleep(1.2)
    results_shot(driver, "Eyring plot", "t07_07_eyring_killed.png")
    results_shot(driver, "singlets 4.2-3.6", "t07_08_results_killed.png")
    driver.execute_script("togglePoint(0, arguments[0])", idx)
    time.sleep(1.0)
    # the text report
    show_tab(driver, "report")
    driver.set_window_size(1440, 1700)
    time.sleep(0.8)
    pre = driver.find_elements(By.CSS_SELECTOR, "#respanels pre, #respanels .card")
    if pre:
        driver.execute_script("arguments[0].scrollIntoView({block:'start'}); window.scrollBy(0, -70)", pre[0])
        time.sleep(0.5)
        shot(driver, "t07_09_report.png", pre[0], crop_h=1600)
    show_tab(driver, "doublets")
    results_shot(driver, "doublets 1.4-1.3", "t07_10_doublets_results.png")


# ---------------------------------------------------------------- tutorial 8
def tutorial_08(driver, session_path=None):
    """The command line's session, reopened in the page: pass the path of the
    coalescent_session.json a run of tutorial_08.json wrote."""
    print("tutorial 8: command line, sessions and output files")
    import json
    session_path = session_path or os.environ.get("TUTORIAL_08_SESSION")
    if not session_path or not os.path.exists(session_path):
        print("  (no session file given: set TUTORIAL_08_SESSION to the command line's coalescent_session.json)")
        return
    with open(session_path) as fh:
        sess = json.load(fh)
    start(driver)
    driver.execute_script("document.getElementById('toast').textContent = '';"
                          "loadSession(arguments[0])", sess)
    ms.wait(driver, "return typeof S !== 'undefined' && S.results && S.results.length > 0"
                    " && /Session restored/.test(document.getElementById('toast').textContent)")
    time.sleep(1.5)
    driver.execute_script("window.scrollTo(0, 0)")
    shot(driver, "t08_01_session_restored.png")
    results_shot(driver, "NCH3 rotation", "t08_02_results.png")


TUTORIALS = {"01": tutorial_01, "02": tutorial_02, "03": tutorial_03, "04": tutorial_04,
             "05": tutorial_05, "06": tutorial_06, "07": tutorial_07, "08": tutorial_08}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8766)
    ap.add_argument("--only", help="tutorial number, e.g. 01")
    a = ap.parse_args(argv)
    ms.BASE = f"http://127.0.0.1:{a.port}"
    os.makedirs(ms.OUT, exist_ok=True)
    from selenium import webdriver
    from selenium.webdriver.chrome.options import Options
    opts = Options()
    for flag in ("--headless=new", "--window-size=1440,900", "--force-device-scale-factor=2",
                 "--hide-scrollbars", "--disable-gpu"):
        opts.add_argument(flag)
    driver = webdriver.Chrome(options=opts)
    try:
        for key, fn in TUTORIALS.items():
            if a.only and a.only != key:
                continue
            fn(driver)
    finally:
        driver.quit()
    return 0


if __name__ == "__main__":
    sys.exit(main())
