#!/usr/bin/env python3
"""The options of the stack figure (step 4): ``font``, ``format``, ``line``,
``width``, and the limits and tick step of a region's chemical-shift axis.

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
                               figure_lines, figure_options, figure_width,
                               plot_stack_figure, write_stack_figure)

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

    print("\n%d check(s) failed" % len(FAILED) if FAILED else "\nall checks passed")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
