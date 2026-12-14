#!/usr/bin/env python3
"""Screenshots of the interface for the manual, taken in headless Chrome.

    python coalescent.py --no-browser            # in another terminal
    python tools/make_screenshots.py [--port 8765]

Needs Google Chrome and the selenium package (pip install selenium; it
fetches a matching chromedriver by itself).  The DMF and synthetic examples
are loaded through the server's API exactly as the page does it, saved as
sessions, reopened in the page and refitted, and the page is photographed
at 2x into webapp/static/docs/.  Used only to make the documentation.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import sys
import tempfile
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "examples"))

from PIL import Image                                         # noqa: E402
from selenium import webdriver                                # noqa: E402
from selenium.webdriver.chrome.options import Options         # noqa: E402
from selenium.webdriver.common.by import By                   # noqa: E402

OUT = os.path.join(ROOT, "webapp", "static", "docs")
EX = os.path.join(ROOT, "examples")
BASE = "http://127.0.0.1:8765"


def post(path, body, headers=None):
    data = body if isinstance(body, bytes) else json.dumps(body).encode()
    h = {"Content-Type": "application/octet-stream" if isinstance(body, bytes)
         else "application/json"}
    h.update(headers or {})
    req = urllib.request.Request(BASE + path, data=data, headers=h, method="POST")
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.loads(r.read())


def get(path):
    with urllib.request.urlopen(BASE + path, timeout=30) as r:
        return json.loads(r.read())


def config_session(config_name):
    """The example configuration turned into a session by the server, exactly
    as the page does when the file is chosen in the picker; the page then
    fits it, so the screenshots carry the benchmark's own numbers."""
    with open(os.path.join(EX, config_name)) as fh:
        text = fh.read()
    j = post("/api/config", {"name": config_name, "text": text})
    if j.get("needs_files"):
        raise SystemExit(f"{config_name}: data not found: {j.get('names')}")
    return j["session"]


def wait(driver, script, timeout=90):
    t0 = time.time()
    while time.time() - t0 < timeout:
        if driver.execute_script(script):
            return
        time.sleep(0.4)
    try:                                                        # what the page says
        status = driver.execute_script(
            "const f = document.getElementById('fitstatus');"
            "return {fitstatus: f && f.textContent, cls: f && f.className,"
            " chip: document.getElementById('filechip').textContent,"
            " toast: document.getElementById('toast').textContent,"
            " job: typeof S !== 'undefined' ? S.job : null}")
        print("  page state:", status)
        for e in driver.get_log("browser")[-15:]:
            print("  console:", e.get("level"), str(e.get("message"))[:300])
    except Exception as exc:                                    # noqa: BLE001
        print("  (no diagnostics:", exc, ")")
    raise SystemExit("timed out waiting for: " + script)


def save(png, name, width=1600, crop_h=None):
    im = Image.open(io.BytesIO(png))
    if crop_h and im.height > crop_h:
        im = im.crop((0, 0, im.width, crop_h))
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    path = os.path.join(OUT, name)
    im.save(path, optimize=True)
    print(f"  {os.path.relpath(path, ROOT)}  {im.width}x{im.height}  {os.path.getsize(path) // 1024} kB")


def open_session(driver, sess):
    driver.execute_script("document.getElementById('toast').textContent = '';"
                          "document.getElementById('fitstatus').textContent = '';"
                          "loadSession(arguments[0])", sess)
    # The restore is asynchronous (spectra, then preprocessing, then the saved
    # results); only then is the page ready for a refit.  S is a top-level
    # const in app.js: a global binding, not a window property.
    wait(driver, "return typeof S !== 'undefined' && S.regions.length > 0"
                 " && S.preDirty === false"
                 " && /Session restored|Set up from/.test(document.getElementById('toast').textContent)")
    time.sleep(0.5)
    driver.execute_script("document.getElementById('btn-fit').click()")
    wait(driver, "return /Fit complete/.test(document.getElementById('fitstatus').textContent)")
    time.sleep(1.5)                                             # plots settle


def card(driver, heading):
    for c in driver.find_elements(By.CSS_SELECTOR, "#respanels .card"):
        h = c.find_elements(By.CSS_SELECTOR, "h3")
        if h and h[0].text.strip().startswith(heading):
            # below the sticky header, which would otherwise sit on the capture
            driver.execute_script("arguments[0].scrollIntoView({block:'start'}); window.scrollBy(0, -70)", c)
            time.sleep(0.4)
            return c
    raise SystemExit("no card " + heading)


def main(argv=None):
    global BASE
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8765)
    a = ap.parse_args(argv)
    BASE = f"http://127.0.0.1:{a.port}"
    os.makedirs(OUT, exist_ok=True)
    for name in ("make_dmf", "make_synthetic"):
        __import__(name).build()

    print("sessions from the example configurations")
    dmf = config_session("config_dmf.json")
    synth = config_session("config_synthetic.json")
    synth["client"]["units"] = "kJ"                 # the benchmark table is in kJ

    opts = Options()
    for flag in ("--headless=new", "--window-size=1440,900", "--force-device-scale-factor=2",
                 "--hide-scrollbars", "--disable-gpu"):
        opts.add_argument(flag)
    driver = webdriver.Chrome(options=opts)
    try:
        driver.get(BASE + "/")
        wait(driver, "return typeof loadSession === 'function'")

        print("DMF: the stack with the fitted lineshapes")
        driver.set_window_size(1440, 1000)
        open_session(driver, dmf)
        driver.execute_script("document.getElementById('toast').hidden = true; window.scrollTo(0, 0)")
        time.sleep(0.6)
        save(driver.get_screenshot_as_png(), "gui_overview.png")
        driver.execute_script("document.getElementById('zoomregion').click()")
        time.sleep(1.5)
        driver.execute_script("document.getElementById('toast').hidden = true")
        save(driver.get_screenshot_as_png(), "gui_zoom.png")
        driver.set_window_size(1440, 1700)
        time.sleep(0.8)
        save(card(driver, "Fits at each temperature").screenshot_as_png, "gui_panels.png", crop_h=1390)

        print("synthetic: results of the uneven-population region")
        open_session(driver, synth)
        driver.set_window_size(1440, 1700)
        time.sleep(0.8)
        # select the doublets tab (clicked through the page: the sticky header
        # covers the tab bar) and make sure its panel is the one showing
        driver.execute_script(
            "for (const b of document.querySelectorAll('#restabs button'))"
            "  if (b.textContent.trim() === 'region_B') b.click();")
        wait(driver, "const h = document.querySelector('#respanels .card h3');"
                     "return !!h && h.textContent.trim().startsWith('region_B')")
        time.sleep(1.5)
        first = driver.find_elements(By.CSS_SELECTOR, "#respanels .card")[0]
        driver.execute_script("arguments[0].scrollIntoView({block:'start'}); window.scrollBy(0, -70)", first)
        time.sleep(0.4)
        save(first.screenshot_as_png, "gui_results.png")
        save(card(driver, "Eyring plot").screenshot_as_png, "gui_eyring.png")
        save(card(driver, "van 't Hoff plot").screenshot_as_png, "gui_vanthoff.png")
    finally:
        driver.quit()
    return 0


if __name__ == "__main__":
    sys.exit(main())
