#!/usr/bin/env python3
"""The options of the stack figure (step 4): ``font``, ``format``, ``line``,
``width``, ``unit``, ``merge``, and the limits and tick step of a region's
chemical-shift axis.

All are optional.  Without them the figure must be what it was before they
existed, one PNG at Arial 9 pt, to the pixel; with them the text changes
size, one file is written per format named (the same picture in each), the
two lines take the thickness and colour asked for, and a region's axis runs
between the limits given with a tick at every step.

    python tests/test_figure_options.py

Exit status 0 when every check passes.  Fits the DMF example (a few seconds).
"""
from __future__ import annotations

import io
import os
import sys
import tempfile

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np                                                      # noqa: E402
from PIL import Image                                                   # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import make_doc_figures as mdf                                          # noqa: E402
import matplotlib.pyplot as plt                                         # noqa: E402
from matplotlib.colors import to_hex                                    # noqa: E402

from coalescent.report import (FIGURE_FORMATS, _draw_stack, _stack_rc,  # noqa: E402
                               _t_label, figure_lines, figure_options, figure_unit,
                               figure_width, plot_stack_figure, write_stack_figure)

FAILED = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what)
    if not ok:
        FAILED.append(what)


def pixels(src):
    return np.asarray(Image.open(src if isinstance(src, str) else io.BytesIO(src)).convert("RGBA"))


def same(a, b):
    A, B = pixels(a), pixels(b)
    return A.shape == B.shape and bool((A == B).all())


def refused(**kw):
    try:
        figure_options("x", **kw)
    except ValueError:
        return True
    return False


def refuses(call, *a, **kw):
    try:
        call(*a, **kw)
    except ValueError:
        return True
    return False


def drawn(cols, **lines):
    """What the figure holds, column by column: axis limits, the ticks
    shown with their labels, and the lines (x range, thickness, colour)."""
    out = []
    with plt.rc_context(_stack_rc(9.0)):
        fig, _ = _draw_stack(cols, 3.3, 9.0, figure_lines(**lines))
        fig.canvas.draw()
        for ax in fig.axes:
            hi, lo = max(ax.get_xlim()), min(ax.get_xlim())
            eps = 1e-6 * (hi - lo)
            ticks = [(round(float(t.get_loc()), 6), t.label1.get_text())
                     for t in ax.xaxis.get_major_ticks() if lo - eps <= t.get_loc() <= hi + eps]
            lines_ = [(float(np.min(ln.get_xdata())), float(np.max(ln.get_xdata())),
                       ln.get_linewidth(), to_hex(ln.get_color()), float(np.max(ln.get_ydata())))
                      for ln in ax.lines]
            box = ax.get_window_extent()
            ext = [t.label1.get_window_extent() for t in ax.xaxis.get_major_ticks()
                   if lo - eps <= t.get_loc() <= hi + eps and t.label1.get_text()]
            out.append({"xlim": ax.get_xlim(), "ticks": ticks, "lines": lines_,
                        "box": (box.x0, box.x1),
                        "labels": (min((e.x0 for e in ext), default=box.x0),
                                   max((e.x1 for e in ext), default=box.x1))})
        plt.close(fig)
    return out


def main():
    print("options")
    check(figure_options(None) == ("figure_stack", 9.0, ["png"]), "nothing asked: figure_stack.png at 9 pt")
    check(figure_options("figure_stack") == ("figure_stack", 9.0, ["png"]), "a name without extension gets .png")
    check(figure_options("fig.v2") == ("fig.v2", 9.0, ["png"]), "an extension that is not a format stays in the name")
    check(figure_options("my.figure.PDF") == ("my.figure", 9.0, ["pdf"]), "the name's own extension is the format when none is asked")
    check(figure_options("a.png", "7.5", ["TIFF", ".pdf", "tiff"]) == ("a", 7.5, ["tiff", "pdf"]),
          "formats: case, leading dot and repeats; the name's extension gives way")
    check(figure_options("a", None, "jpg, svg;eps") == ("a", 9.0, ["jpg", "svg", "eps"]), "formats as one string")
    check(refused(font=2) and refused(font=40) and refused(font="big") and refused(font=float("nan")),
          "a font size outside 4-24 pt, or not a number, is refused")
    check(refused(formats=["gif"]) and refused(formats="png, doc"), "an unknown format is refused")
    check(figure_lines() == (1.0, 0.4, "crimson"), "line: nothing asked is 1 pt, 0.4 pt, the usual red")
    check(figure_lines("0.8", 0.5, "Green") == (0.8, 0.5, "green"), "line: 0.8, 0.5, green")
    check(figure_lines(color="#1f77b4") == (1.0, 0.4, "#1f77b4"), "line: a colour alone, as #rrggbb")
    check(refuses(figure_lines, spectrum=9) and refuses(figure_lines, fit=0) and refuses(figure_lines, fit="x"),
          "line: a thickness outside 0.1-5 pt, or not a number, is refused")
    check(refuses(figure_lines, color="greeen"), "line: an unknown colour is refused")
    check(figure_width() == 3.3 and figure_width(6.5) == 6.5, "width: nothing asked is 3.3 in; a number is inches")
    check(figure_width("3.5") == 3.5 and figure_width("3.5 in") == 3.5, "width: 3.5 and 3.5 in are 3.5 in")
    check(abs(figure_width("8.9 cm") - 8.9 / 2.54) < 1e-12 and abs(figure_width("17.8CM") - 17.8 / 2.54) < 1e-12,
          "width: 8.9 cm is 8.9 / 2.54 in")
    check(all(refuses(figure_width, v) for v in (0.5, 25, "2 cm", "89 mm", "wide", "-3", "3,5")),
          "width: outside 1-20 in, another unit or no number is refused")

    print("figure (DMF example)")
    fits, _, _ = mdf.fit_config("config_dmf.json", "kcal")
    cols = [{"fit": fits["NCH3 rotation"], "temps": [350, 370, 390, 400, 410, 420, 440],
             "hide": [False] * 7}]
    with tempfile.TemporaryDirectory(prefix="coalescent_figopt_") as tmp:
        ref = os.path.join(tmp, "reference.png")
        plot_stack_figure(cols, ref, 3.3)
        check(same(write_stack_figure(cols, tmp, "said", 3.3, spectrum=1, fit=0.4, color="crimson")["files"][0], ref),
              "line: 1, 0.4 and the usual red are the defaults")
        check(not same(write_stack_figure(cols, tmp, "green", 3.3, color="green")["files"][0], ref),
              "line: green is another picture")
        made = write_stack_figure(cols, tmp, None, 3.3)
        check([os.path.basename(p) for p in made["files"]] == ["figure_stack.png"], "no option: one file, figure_stack.png")
        check(same(made["files"][0], ref), "no option: the same picture as plot_stack_figure draws")
        check(made["png"] == open(made["files"][0], "rb").read(), "the preview is the PNG file")
        nine = write_stack_figure(cols, tmp, "nine", 3.3, font=9, formats=["png"])
        check(same(nine["files"][0], ref), "font: 9 and format: png are the defaults")

        small = write_stack_figure(cols, tmp, "small", 3.3, font=7)
        large = write_stack_figure(cols, tmp, "large", 3.3, font=14)
        hs, h9, hl = (pixels(m["files"][0]).shape[0] for m in (small, nine, large))
        ws = {pixels(m["files"][0]).shape[1] for m in (small, nine, large)}
        check(hs < h9 < hl and len(ws) == 1, f"font 7 / 9 / 14: heights {hs} < {h9} < {hl} px, same width")
        check(not same(small["files"][0], ref) and not same(large["files"][0], ref), "another font size is another picture")

        fmts = [f for f in FIGURE_FORMATS if f != "ps"]
        allf = write_stack_figure(cols, tmp, "every.png", 3.3, font=8, formats=fmts)
        check([os.path.basename(p) for p in allf["files"]] == [f"every.{f}" for f in fmts],
              "one file per format, named <name>.<format>, in the order asked")
        check(all(os.path.getsize(p) > 1000 for p in allf["files"]), "no file is empty")
        png = allf["files"][fmts.index("png")]
        size = Image.open(png).size
        for f in ("jpg", "jpeg", "tif", "tiff", "webp"):
            im = Image.open(allf["files"][fmts.index(f)])
            check(im.size == size, f"{f}: {im.size[0]} x {im.size[1]} px like the PNG")
        for f in ("png", "jpg", "tif"):
            dpi = Image.open(allf["files"][fmts.index(f)]).info.get("dpi") or (0, 0)
            check(abs(float(dpi[0]) - 600) < 1, f"{f}: 600 dpi")
        check(same(allf["files"][fmts.index("tif")], png), "tif: the pixels of the PNG (lossless)")
        svg = open(allf["files"][fmts.index("svg")], encoding="utf-8").read()
        check("<svg" in svg and svg.count("<text") >= 8 and "Arial" in svg,
              "svg: the text is text, in Arial")
        pdf = open(allf["files"][fmts.index("pdf")], "rb").read()
        check(pdf.startswith(b"%PDF") and b"Arial" in pdf and b"/Type3" not in pdf,
              "pdf: Arial embedded as a font, not as drawn shapes")
        check(open(allf["files"][fmts.index("eps")], "rb").read(4) == b"%!PS", "eps: a PostScript file")

        vec = write_stack_figure(cols, tmp, "vector", 3.3, font=8, formats="pdf svg")
        check(sorted(os.listdir(tmp)).count("vector.png") == 0, "format: pdf svg writes no PNG file")
        check(vec["png"][:4] == b"\x89PNG" and same(vec["png"], png),
              "and still returns the picture as a PNG for the preview")

    print("lines and axis (DMF example)")
    temps = [350, 390, 440]
    col = {"fit": fits["NCH3 rotation"], "temps": temps, "hide": [False] * 3}
    d0 = drawn([col])[0]
    data0, fit0 = d0["lines"][0], d0["lines"][1]
    check((data0[2], data0[3], fit0[2], fit0[3]) == (1.0, "#000000", 0.4, to_hex("crimson")),
          "no line option: spectrum 1 pt black, fit 0.4 pt red")
    d1 = drawn([col], spectrum=0.6, fit=1.2, color="green")[0]
    check(all((ln[2], ln[3]) == ((0.6, "#000000") if i % 2 == 0 else (1.2, to_hex("green")))
              for i, ln in enumerate(d1["lines"])), "line: 0.6, 1.2, green on every trace")
    lo, hi = min(d0["xlim"]), max(d0["xlim"])
    a, b = round(hi - 0.02, 2), round(lo + 0.02, 2)              # inside the region
    step = 0.05
    d2 = drawn([dict(col, xlim=[a, b], tick=step)])[0]
    check(tuple(d2["xlim"]) == (a, b), f"limits {a}, {b}: the axis runs from {a} to {b} ppm, downfield at the left")
    check(tuple(drawn([dict(col, xlim=[b, a])])[0]["xlim"]) == (a, b), "limits given upfield first: the same axis")
    want = [round(k * step, 6) for k in range(int(np.ceil(b / step - 1e-9)), int(np.floor(a / step + 1e-9)) + 1)]
    check(sorted(t[0] for t in d2["ticks"]) == want, f"tick step {step}: ticks at {want[-1]:.2f} ... {want[0]:.2f}, every multiple")
    check(all(lab == f"{loc:.2f}" for loc, lab in d2["ticks"]), "tick labels carry the decimals of the step")
    check(all(b - 1e-9 <= ln[0] and ln[1] <= a + 1e-9 for ln in d2["lines"]), "nothing is drawn outside the limits")
    check(all(abs((ln[4] - n * 1.35) - 1.0) < 1e-9 for n, ln in enumerate(d2["lines"][1::2])),
          "each fit is scaled to its highest point between the limits")
    d3 = drawn([dict(col, xlim=[hi + 0.1, lo - 0.1])])[0]
    check(tuple(d3["xlim"]) == (hi + 0.1, lo - 0.1) and abs(d3["lines"][0][0] - lo) < 1e-9
          and abs(d3["lines"][0][1] - hi) < 1e-9, "limits wider than the region: the axis widens, the data stay those of the region")
    check(refuses(drawn, [dict(col, xlim=[hi + 2, hi + 1])]), "limits beside the region: refused, there is nothing to draw")
    check(refuses(drawn, [dict(col, xlim=[a, a])]) and refuses(drawn, [dict(col, xlim=[a, b], tick=0)])
          and refuses(drawn, [dict(col, xlim=[a, b], tick=1e-4)]),
          "equal limits, a zero step and a step that makes hundreds of ticks are refused")
    # two columns with a tick, and so a label, at each end: the labels must not run into each other
    two = drawn([dict(col, xlim=[a, b], tick=round(a - b, 2)), dict(col, xlim=[a, b], tick=round(a - b, 2))])
    check(two[0]["labels"][1] < two[1]["labels"][0],
          "two columns with labels at their ends: %.0f px between the labels" % (two[1]["labels"][0] - two[0]["labels"][1]))
    plain = drawn([col, col])
    check(abs((plain[1]["box"][0] - plain[0]["box"][1]) / 100.0 * 25.4 - 2.0) < 0.05,
          "two plain columns stay 2 mm apart")

    print("width (DMF example)")
    with tempfile.TemporaryDirectory(prefix="coalescent_figwidth_") as tmp:
        ref = write_stack_figure([col], tmp, "w_default", None)["files"][0]
        h = pixels(ref).shape[0]
        check(pixels(ref).shape[1] == 1980 and same(write_stack_figure([col], tmp, "w_33", 3.3)["files"][0], ref),
              "no width: 3.3 in, 1980 px at 600 dpi, the figure of width 3.3")
        for asked, inches in ((5, 5.0), ("8.9 cm", 8.9 / 2.54), ("17.8 cm", 17.8 / 2.54)):
            shape = pixels(write_stack_figure([col], tmp, "w_x", asked)["files"][0]).shape
            check(abs(shape[1] - inches * 600) <= 1 and shape[0] == h,
                  f"width: {asked}: {shape[1]} px wide = {shape[1] / 600:.3f} in, the height unchanged")
        check(refuses(write_stack_figure, [col], tmp, "w_bad", 30), "a width of 30 in is refused")
        check(refuses(write_stack_figure, [col] * 5, tmp, "w_narrow", 1.0),
              "five columns in 1 in are refused: too narrow")
        check(not refuses(write_stack_figure, [col] * 2, tmp, "w_two", "5 cm"), "two columns in 5 cm are drawn")

    print("from a saved session, without fitting again (DMF example)")
    # what coalescent_session.json holds for the region: the fitted curves,
    # rounded as the file rounds them, after a trip through JSON
    import json
    from webapp.server import result_payload
    reg = fits["NCH3 rotation"]
    saved = json.loads(json.dumps(result_payload(reg, reg.model.spec)))
    curves = [{"T": p["T"], "ppm": p["ppm"], "data": p["data"], "fit": p["fit"]} for p in saved["panels"]]
    check(len(curves) == len(reg.theta_independent_T) and saved["region"] == reg.model.spec.name,
          "the session holds a fitted curve for each of the %d spectra" % len(curves))

    def close(a, b):
        """Sizes equal, and no pixel further apart than a rounding of the
        saved curves can make it (they are kept to 1e-5 ppm)."""
        A, B = pixels(a).astype(int), pixels(b).astype(int)
        if A.shape != B.shape:
            return False, "sizes differ"
        d = np.abs(A - B)
        return bool(d.max() <= 40 and (d > 0).mean() < 0.02), "largest difference %d of 255" % d.max()

    with tempfile.TemporaryDirectory(prefix="coalescent_figsess_") as tmp:
        for tag, look, kw in (
                ("plain", {}, {}),
                ("limits, ticks, font, line", {"xlim": [a, b], "tick": step},
                 {"font": 8, "spectrum": 0.8, "fit": 0.6, "color": "green"})):
            base = {"temps": temps, "hide": [False] * 3}
            one = write_stack_figure([dict(base, fit=reg, **look)], tmp, "fit_" + tag[:5], 3.3, **kw)
            two = write_stack_figure([dict(base, name=saved["region"], curves=curves, **look)], tmp,
                                     "session_" + tag[:5], 3.3, **kw)
            ok, how = close(one["files"][0], two["files"][0])
            check(ok, f"{tag}: the figure from the session is the figure from the fit ({how})")
        ask = [350, 395, 440]                                   # 395 K was not recorded
        one = write_stack_figure([{"fit": reg, "temps": ask, "hide": [False] * 3}], tmp, "fit_gap", 3.3)
        two = write_stack_figure([{"name": saved["region"], "curves": curves, "temps": ask,
                                   "hide": [False] * 3}], tmp, "session_gap", 3.3)
        check(one["missing"] == two["missing"] == [[395]], "a temperature the region has no spectrum at is named, as with a fit")
        check(close(one["files"][0], two["files"][0])[0], "and the figure without it is the same")
        check(refuses(write_stack_figure, [{"name": saved["region"], "curves": curves, "temps": temps,
                                            "hide": [False] * 3, "xlim": [9, 8]}], tmp, "x", 3.3),
              "limits beside the region are refused from a session too")

    print("merged regions: several regions on one axis (the DMF region cut in two)")
    # two regions made of the two ends of the saved curves, and the spectra
    # they were cut from
    def part(name, f0, f1, only=None):
        out = []
        for c in curves:
            if only is not None and not any(abs(c["T"] - t) <= 0.3 for t in only):
                continue
            n = len(c["ppm"])
            i, j = int(round(f0 * n)), int(round(f1 * n))
            out.append({"T": c["T"], "ppm": c["ppm"][i:j], "data": c["data"][i:j], "fit": c["fit"][i:j]})
        return {"name": name, "curves": out}

    spectra = [{"T": c["T"], "ppm": c["ppm"], "data": c["data"]} for c in curves]
    base = {"temps": temps, "hide": [False] * 3}
    whole = dict(base, name=saved["region"], curves=curves)
    halves = dict(base, merge=[part("A", 0, 0.5), part("B", 0.5, 1)], spectra=spectra)
    apart = dict(base, merge=[part("A", 0, 0.4), part("B", 0.6, 1)])
    with tempfile.TemporaryDirectory(prefix="coalescent_figmerge_") as tmp:
        one = write_stack_figure([whole], tmp, "whole", 3.3)
        two = write_stack_figure([halves], tmp, "halves", 3.3)
        # the same picture, but for the fit line, which stops at the cut and
        # starts again at the next point: a few pixels in a few columns
        A, B = pixels(one["files"][0]).astype(int), pixels(two["files"][0]).astype(int)
        far = np.nonzero((np.abs(A - B).max(axis=2) > 40) if A.shape == B.shape else np.ones(A.shape[:2], bool))[1]
        check(A.shape == B.shape and 0 < far.size < 300 and far.max() - far.min() < 25,
              "a region cut in two and merged is the picture of the region, but for the fit line at the cut "
              "(%d pixels in %d columns of %d)" % (far.size, far.max() - far.min() + 1 if far.size else 0, A.shape[1]))
        check(two["missing"] == [[], []], "nothing missing: one list for each merged region")
        short = dict(base, merge=[part("A", 0, 0.5), part("B", 0.5, 1, only=[temps[0], temps[2]])])
        made = write_stack_figure([dict(base, name="C", curves=curves), short], tmp, "short", 6.5)
        check(made["missing"] == [[], [], [temps[1]]],
              "a temperature one merged region lacks is named for that region, and the others are drawn")
        check(refuses(write_stack_figure, [dict(apart, xlim=[20, 19])], tmp, "x", 3.3),
              "limits that hold nothing of the merged regions are refused")
        try:
            write_stack_figure([dict(apart, xlim=[20, 19])], tmp, "x", 3.3)
        except ValueError as e:
            check(str(e).startswith("merge: no fitted region lies between 20 and 19 ppm") and "A + B" in str(e),
                  "and the message says so, naming the merged regions (A + B)")

    def row(col, n=0):
        """The lines of row n of a one-column figure, after taking the row's offset off the heights."""
        per = len(drawn([col])[0]["lines"]) // 3
        return [ln[:4] + (ln[4] - n * 1.35,) for ln in drawn([col])[0]["lines"][n * per:(n + 1) * per]]

    # one baseline and one scale for the regions of a row: heights compare as in the spectrum
    c0 = min(curves, key=lambda c: abs(c["T"] - temps[0]))
    fit0 = np.asarray(c0["fit"], float)
    b0, k = float(np.median(fit0)), len(fit0) // 2
    t0 = float(fit0.max() - b0)
    want = [(float(fit0[:k].max()) - b0) / t0, (float(fit0[k:].max()) - b0) / t0]
    got = row(dict(halves, spectra=None))
    check(len(got) == 4 and abs(got[1][4] - want[0]) < 1e-9 and abs(got[3][4] - want[1]) < 1e-9
          and abs(max(want) - 1.0) < 1e-12,
          "merged regions share the baseline and the scale of the row (%.3f and %.3f of the tallest)" % tuple(want))
    # between two regions that do not touch: nothing, or the measured spectrum
    check(len(row(apart)) == 4, "regions that do not touch, no spectra at hand: nothing is drawn between them")
    got = row(dict(apart, spectra=spectra))
    xa = [np.asarray(c0["ppm"], float)[: int(round(0.4 * len(fit0)))], np.asarray(c0["ppm"], float)[int(round(0.6 * len(fit0))):]]
    gap = sorted([float(xa[0].min()), float(xa[0].max()), float(xa[1].min()), float(xa[1].max())])[1:3]
    check(len(got) == 5 and got[4][3] == "#000000" and got[4][2] == 1.0
          and abs(got[4][0] - gap[0]) < 1e-9 and abs(got[4][1] - gap[1]) < 1e-9,
          "with the spectra, the measured trace joins them, in black, from %.3f to %.3f ppm" % tuple(gap))
    # spectra that are not those the regions were cut from: processed again since the fit
    for tag, other in (("moved up", [dict(sp, data=[v + 0.2 * t0 for v in sp["data"]]) for sp in spectra]),
                       ("moved along the axis", [dict(sp, ppm=[v + 0.004 for v in sp["ppm"]]) for sp in spectra])):
        try:
            row(dict(apart, spectra=other))
            check(False, f"spectra {tag} since the fit are refused")
        except ValueError as e:
            check(str(e).startswith("merge: the spectrum at") and "fit again" in str(e),
                  f"spectra {tag} since the fit are refused, with the advice to fit again")
    lapped = dict(base, merge=[part("A", 0, 0.55), part("B", 0.45, 1)],
                  spectra=[dict(sp, data=[v + 0.2 * t0 for v in sp["data"]]) for sp in spectra])
    check(len(row(lapped)) == 4, "regions that overlap leave no stretch to fill: the spectra are not looked at")
    tall = []
    for sp in spectra:
        x, y = np.asarray(sp["ppm"], float), np.asarray(sp["data"], float).copy()
        y[(x > gap[0]) & (x < gap[1])] += 50 * t0
        tall.append(dict(sp, data=y.tolist()))
    got = row(dict(apart, spectra=tall))
    check(len(got) == 5 and abs(got[4][4] - 1.2) < 1e-9, "a signal between the regions taller than the fitted ones is cut off at the row height")
    # with limits, the measured spectrum runs all along the axis: before the
    # first region, between the regions and after the last
    xs = np.asarray(c0["ppm"], float)
    full = [float(xs.max()), float(xs.min())]
    inner = dict(base, merge=[part("A", 0.2, 0.4), part("B", 0.6, 0.8)], spectra=spectra)
    got = row(dict(inner, xlim=full))
    black = [ln for ln in got if ln[3] == "#000000"]
    check(len(got) == 7 and len(black) == 5
          and abs(min(ln[0] for ln in black) - full[1]) < 1e-9 and abs(max(ln[1] for ln in black) - full[0]) < 1e-9,
          "limits on a merged column: the measured spectrum is drawn from one limit to the other (%.3f to %.3f ppm)" % tuple(full))
    check(len(row(inner)) == 5, "without limits it is drawn between the regions only")
    check(len(row(dict(inner, xlim=full, spectra=None))) == 4, "and without the spectra, the regions alone")
    got = row(dict(base, merge=[part("A", 0.3, 0.6)], spectra=spectra, xlim=full))
    check(len(got) == 4 and sum(ln[3] == "#000000" for ln in got) == 3,
          "one region with limits: its fit, and the spectrum on both sides")
    mid = sorted([float(xs[int(round(0.45 * len(xs)))]), float(xs[int(round(0.95 * len(xs)))])], reverse=True)
    both = row(dict(inner, xlim=full))
    hi_half = [p for p in (part("A", 0.2, 0.4), part("B", 0.6, 0.8))
               if min(p["curves"][0]["ppm"]) >= mid[1] and max(p["curves"][0]["ppm"]) <= mid[0]]
    got = row(dict(inner, xlim=mid))
    check(len(hi_half) == 1 and len(got) < len(both) and sum(ln[3] != "#000000" for ln in got) == 1,
          "a region outside the limits is left out: one fit drawn of two")
    # limits and ticks of the common axis
    d = drawn([dict(halves, xlim=[a, b], tick=step)])[0]
    check(tuple(round(v, 6) for v in d["xlim"]) == (a, b) and len(d["ticks"]) >= 2,
          "a merged column takes limits and a tick step like any region")
    # a merged column is as wide as the columns it replaces
    with plt.rc_context(_stack_rc(9.0)):
        fig, _ = _draw_stack([whole, dict(halves, spectra=None)], 6.5, 9.0)
        w = [ax.get_position().width for ax in fig.axes]
        plt.close(fig)
    check(abs(w[1] / w[0] - 2.0) < 1e-6, "two merged regions take the width of two columns (%.3f)" % (w[1] / w[0]))

    print("unit: the temperatures in kelvin or in degrees Celsius (DMF example)")
    check(figure_unit() == "K" and all(figure_unit(u) == "K" for u in ("K", "k", "Kelvin")),
          "unit: nothing asked is kelvin; K and Kelvin are kelvin")
    check(all(figure_unit(u) == "C" for u in ("C", "c", "Celsius", "\u00b0C", " celsius ")), "unit: C, Celsius and \u00b0C are degrees Celsius")
    check(all(refuses(figure_unit, u) for u in ("F", "", "warm", 3)), "unit: anything else is refused")
    check([_t_label(T, None, "C") for T in (298.15, 350, 273.15, 248, 263.15)] == ["25", "76.85", "0", "\u221225.15", "\u221210"],
          "Celsius labels: 298.15 K is 25, 350 K is 76.85, 248 K is \u221225.15 with a true minus sign")
    check([_t_label(T, 0, "C") for T in (298.15, 350, 273, 248)] == ["25", "77", "0", "\u221225"]
          and _t_label(248, 1, "C") == "\u221225.2" and _t_label(273.15, 1, "C") == "0.0",
          "Celsius labels with decimals asked for: rounded on the decimal digits, no minus zero")
    check([_t_label(T) for T in (298.15, 350, 248)] == ["298.15", "350", "248"] and _t_label(298.15, 1) == "298.2",
          "kelvin labels are what they were")

    def texts(cols, unit=None):
        """The temperature labels of each column of the figure, bottom to top."""
        with plt.rc_context(_stack_rc(9.0)):
            fig, _ = _draw_stack(cols, 3.3, 9.0, figure_lines(), figure_unit(unit))
            out = [[t.get_text() for t in ax.texts] for ax in fig.axes]
            plt.close(fig)
        return out

    reg_col = {"fit": fits["NCH3 rotation"], "temps": temps, "hide": [False] * 3}
    check(texts([reg_col]) == [["350", "390", "440"]] and texts([reg_col], "K") == [["350", "390", "440"]],
          "labels beside the traces are in kelvin without the line, and with unit: K")
    check(texts([reg_col], "C") == [["76.85", "116.85", "166.85"]], "with unit: C they are in degrees Celsius")
    check(texts([{"labels": temps, "decimals": 0}, reg_col], "celsius") == [["77", "117", "167"], []],
          "a column of temperatures follows the unit, with the decimals asked for")
    with tempfile.TemporaryDirectory(prefix="coalescent_figunit_") as tmp:
        k0 = write_stack_figure([reg_col], tmp, "k0", 3.3)
        k1 = write_stack_figure([reg_col], tmp, "k1", 3.3, unit="Kelvin")
        c1 = write_stack_figure([reg_col], tmp, "c1", 3.3, unit="C")
        check(same(k0["files"][0], k1["files"][0]), "unit: K gives the figure made without the line, to the pixel")
        A, B = pixels(k0["files"][0]).astype(int), pixels(c1["files"][0]).astype(int)
        differ = np.nonzero(np.abs(A - B).max(axis=2) > 0) if A.shape == B.shape else None
        check(differ is not None and differ[0].size > 0 and differ[1].max() < 0.3 * A.shape[1],
              "unit: C changes the labels at the left and nothing else in the picture")
        check(refuses(write_stack_figure, [reg_col], tmp, "x", 3.3, unit="F"), "an unknown unit is refused by the figure")

    print("the figure box in the session file")
    from coalescent.session import FILENAME, build_session, keep_figure_box, write_session
    with tempfile.TemporaryDirectory(prefix="coalescent_figbox_") as tmp:
        sess = build_session({"kind": "xlsx", "name": "x.xlsx"}, {"normalise": "max"},
                             {"sf": 400.13, "outdir": tmp, "figspec": "1: 350, 390", "figwidth": "3.3",
                              "figname": "figure_stack.png", "regions": [{"name": "A", "link": "g"}]},
                             [saved], [{"group": "g", "regions": ["A"]}])
        path = write_session(tmp, sess)
        before = open(path, "rb").read()
        box = {"figspec": "merge, 3.30, 2.90: 1, 2\n1: 350, 390\nfont: 8", "figwidth": "6.5", "figname": "both.pdf"}
        check(keep_figure_box(tmp, "1999-01-01T00:00:00", box) is False and open(path, "rb").read() == before,
              "another session in the folder (saved at another time) is left alone")
        check(keep_figure_box(os.path.join(tmp, "nowhere"), sess["saved"], box) is False,
              "no session file in the folder: nothing is written")
        check(not os.path.exists(os.path.join(tmp, "nowhere")), "and no folder is made for it")
        check(keep_figure_box(tmp, sess["saved"], box) is True, "the session of the page takes the figure box")
        now = json.load(open(path))
        check(all(now["client"][k] == v for k, v in box.items()), "the file holds the specification, the width and the name")
        same_else = ({k: v for k, v in now.items() if k != "client"} == json.loads(json.dumps({k: v for k, v in sess.items() if k != "client"}))
                     and {k: v for k, v in now["client"].items() if k not in box} == {k: v for k, v in sess["client"].items() if k not in box})
        check(same_else and now["saved"] == sess["saved"] and now["client"]["regions"][0]["link"] == "g",
              "and nothing else in it has changed: results, regions, their link group, the time it carries")
        check(sorted(os.listdir(tmp)) == [FILENAME], "no other file is left in the folder")
        stamp = os.stat(path).st_mtime_ns
        check(keep_figure_box(tmp, sess["saved"], box) is True and os.stat(path).st_mtime_ns == stamp,
              "a box the file already holds does not rewrite it")
        open(path, "w").write("{ not json")
        check(keep_figure_box(tmp, sess["saved"], box) is False, "a file that cannot be read is left alone")

    print("\n%d check(s) failed" % len(FAILED) if FAILED else "\nall checks passed")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
