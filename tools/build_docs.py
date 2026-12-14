#!/usr/bin/env python3
"""Build the HTML documentation that the app serves from webapp/static/.

    python tools/build_docs.py

MANUAL.md, METHODS.md and examples/BENCHMARKS.md are converted to
manual.html, methods.html and benchmarks.html, self-contained (inline style,
no scripts), with a table of contents; every tutorials/*.md becomes the
.html next to it (images from tutorials/img/).  The manual is also written as
MANUAL.html at the top of the package: one file with its figures embedded,
which opens in any browser without the app and can be sent on its own.
Needs the pure-Python ``markdown`` package (``pip install markdown``); it is
used only here, never by the app.  Rerun after editing the Markdown or
regenerating the benchmarks.
"""
from __future__ import annotations

import base64
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

try:
    import markdown
except ImportError:                                            # pragma: no cover
    raise SystemExit("needs the 'markdown' package:  python3 -m pip install markdown")

from coalescent import __version__                                   # noqa: E402

REPO = "https://github.com/masson-group-ohiouniversity/Coalescent"
DOCS = [("MANUAL.md", "manual.html", "Manual"),
        ("METHODS.md", "methods.html", "Methods"),
        (os.path.join("examples", "BENCHMARKS.md"), "benchmarks.html", "Benchmarks")]
LINKS = {"MANUAL.md": "manual.html", "METHODS.md": "methods.html",
         "examples/BENCHMARKS.md": "benchmarks.html",
         "CITATION.cff": f"{REPO}/blob/main/CITATION.cff",
         "LICENSE": f"{REPO}/blob/main/LICENSE"}

STYLE = """
:root{--bg:#f7f7f5;--panel:#fff;--ink:#1c1c1a;--muted:#6b6b66;--line:#e2e2dd;
  --accent:#a4243b;--blue:#2f5d8a;
  --font:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
  --mono:ui-monospace,SFMono-Regular,Menlo,monospace}
*{box-sizing:border-box}
html{scroll-behavior:smooth}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 var(--font)}
.top{position:sticky;top:0;z-index:5;display:flex;gap:14px;align-items:center;
  padding:10px 20px;background:var(--panel);border-bottom:1px solid var(--line)}
.top b{font-size:15px}
.top a{color:var(--muted);text-decoration:none;font-size:13px;padding:3px 8px;border-radius:6px}
.top a:hover{background:var(--bg);color:var(--ink)}
.top a.on{color:var(--ink);font-weight:600}
.top .sp{flex:1}
.wrap{display:grid;grid-template-columns:230px minmax(0,1fr);gap:36px;
  max-width:1700px;margin:0 auto;padding:24px 28px 80px}
nav.toc{position:sticky;top:58px;align-self:start;max-height:calc(100vh - 70px);
  overflow:auto;font-size:13px;padding-right:8px}
nav.toc ul{list-style:none;margin:0;padding:0}
nav.toc ul ul{padding-left:12px;margin:2px 0 6px}
nav.toc li{margin:3px 0}
nav.toc a{color:var(--muted);text-decoration:none}
nav.toc a:hover{color:var(--ink)}
main{min-width:0}
h1,h2,h3,h4{scroll-margin-top:64px}
h1{font-size:26px;letter-spacing:-.01em;margin:0 0 18px}
h2{font-size:20px;margin:40px 0 10px;padding-top:6px;border-top:1px solid var(--line)}
h3{font-size:16px;margin:26px 0 8px}
h4{font-size:14px;margin:18px 0 6px}
a{color:var(--blue)}
code{font:13px/1.4 var(--mono);background:#ececea;border-radius:4px;padding:1px 4px}
pre{background:#1c1c1a;color:#f3f3f0;padding:12px 14px;border-radius:8px;overflow:auto;
  font:12.5px/1.5 var(--mono)}
pre code{background:none;color:inherit;padding:0;font-size:inherit}
table{border-collapse:collapse;margin:10px 0 18px;font-size:13.5px;display:block;overflow:auto;max-width:100%}
th,td{border:1px solid var(--line);padding:5px 9px;text-align:left;vertical-align:top;background:var(--panel)}
th{background:#efefec;font-weight:600}
ul,ol{padding-left:22px}
li{margin:4px 0}
li>ul,li>ol{margin-top:4px}
figure{margin:22px 0;max-width:100%}
figure img{max-width:100%;height:auto;border:1px solid var(--line);border-radius:6px;background:#fff}
figure img.natural{display:block}
figcaption{font-size:13px;color:var(--muted);margin-top:7px;line-height:1.45}
.figrow{display:flex;gap:16px;flex-wrap:wrap;align-items:flex-start;max-width:100%}
.figrow figure{flex:1 1 260px;margin:12px 0}
footer{margin-top:50px;font-size:12px;color:var(--muted)}
@media (max-width:900px){.wrap{grid-template-columns:1fr;gap:14px}
  nav.toc{position:static;max-height:none;border-bottom:1px solid var(--line);padding-bottom:10px}}
@media print{.top,nav.toc{display:none}.wrap{display:block;padding:0}pre{color:#000;background:#f2f2f2}}
"""

PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Coalescent — {label}</title>
<style>{style}</style>
</head>
<body>
<div class="top"><b>Coalescent</b>{nav}<span class="sp"></span><a href="{up}index.html" title="the application, when this page is served by it">app</a><a href="{repo}">GitHub</a></div>
<div class="wrap">
<nav class="toc">{toc}</nav>
<main>
{body}
<footer>Coalescent {version}. Generated from <code>{src}</code> by <code>tools/build_docs.py</code>.</footer>
</main>
</div>
</body>
</html>
"""


def rewrite_links(text: str, up: str = "") -> str:
    """Markdown links to the repository files become links to the generated
    pages; ``up`` is the path from the page being built to the app's root
    ("../" for a tutorial page)."""
    def repl(m):
        target = m.group(2)
        new = LINKS.get(target, target)
        if new.endswith(".html") and "/" not in new:
            new = up + new
        return f"[{m.group(1)}]({new})"
    text = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)", repl, text)
    # figures live in webapp/static/docs/, next to the generated pages
    return text.replace('src="webapp/static/', 'src="' + up)


def nav_links(current, up=""):
    items = [(up + o, l, o == current) for _, o, l in DOCS]
    items.append((up + "tutorials/index.html", "Tutorials", current == "tutorials"))
    return "".join(f'<a href="{href}"{" class=on" if on else ""}>{label}</a>'
                   for href, label, on in items)


def natural_size(body, page_dir):
    """Screenshots are taken at twice the screen resolution.  A capture of
    the whole window is shown scaled down to the text width, but a capture
    of the sidebar (about 300 CSS pixels wide) would be blown up to more
    than twice its real size by the same rule and break the flow of the
    page.  Any image narrower than 800 device pixels is therefore shown at
    its natural size, as the reader sees it in the app."""
    try:
        from PIL import Image
    except ImportError:                                        # pragma: no cover
        return body

    def fix(m):
        tag, src = m.group(0), m.group(1)
        path = os.path.join(page_dir, src)
        if not os.path.isfile(path) or 'style="' in tag:
            return tag
        with Image.open(path) as im:
            w = im.width
        if w > 800:
            return tag
        return tag[:-1] + f' style="width:{w // 2}px" class="natural">'
    return re.sub(r'<img src="([^"]+)"[^>]*>', fix, body)


def build(src, out, label, dest=None, up="", current=None):
    with open(os.path.join(ROOT, src), encoding="utf-8") as fh:
        text = rewrite_links(fh.read(), up)
    md = markdown.Markdown(extensions=["tables", "fenced_code", "toc", "sane_lists"],
                           extension_configs={"toc": {"toc_depth": "2-3"}})
    body = md.convert(text)
    page_dir = os.path.dirname(dest) if dest else os.path.join(ROOT, "webapp", "static")
    body = natural_size(body, page_dir)
    nav = nav_links(current or out, up)
    html = PAGE.format(label=label, style=STYLE, nav=nav, toc=md.toc, body=body,
                       version=__version__, src=src.replace(os.sep, "/"), repo=REPO,
                       up=up)
    dest = dest or os.path.join(ROOT, "webapp", "static", out)
    with open(dest, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"{src} -> {os.path.relpath(dest, ROOT)}  ({len(html) // 1024} kB)")


def build_tutorials():
    tdir = os.path.join(ROOT, "tutorials")
    if not os.path.isdir(tdir):
        return
    for name in sorted(os.listdir(tdir)):
        if not name.endswith(".md"):
            continue
        with open(os.path.join(tdir, name), encoding="utf-8") as fh:
            first = next((l for l in fh if l.startswith("# ")), "# Tutorial")
        build(os.path.join("tutorials", name), name[:-3] + ".html", first[2:].strip(),
              dest=os.path.join(tdir, name[:-3] + ".html"), up="../", current="tutorials")


def standalone(out="manual.html", dest="MANUAL.html"):
    """The manual as one file at the top of the package.  It is the page the
    app serves, with every figure embedded, so it opens by double-click, with
    no server and no folder of images beside it.  The links to the other
    pages point into the package (they work while the file sits at its top);
    the link to the running app is dropped."""
    static = os.path.join(ROOT, "webapp", "static")
    with open(os.path.join(static, out), encoding="utf-8") as fh:
        html = fh.read()

    def embed(m):
        with open(os.path.join(static, m.group(1)), "rb") as fh:
            data = base64.b64encode(fh.read()).decode("ascii")
        return f'src="data:image/png;base64,{data}"'
    html, n = re.subn(r'src="(docs/[^"]+\.png)"', embed, html)
    html = re.sub(r'href="(methods|benchmarks)\.html', r'href="webapp/static/\1.html', html)
    html = html.replace(f'href="{out}"', 'href="#"')
    html = re.sub(r'<a href="index\.html"[^>]*>app</a>', "", html)
    html = html.replace("</code>.</footer>",
                        "</code>. One self-contained file: the figures are embedded.</footer>")
    left = re.findall(r'src="(?!data:)[^"]*"', html)
    if left:                                                   # pragma: no cover
        raise SystemExit(f"{dest}: not self-contained, still loads {left[:3]}")
    with open(os.path.join(ROOT, dest), "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"{out} -> {dest}  ({n} figures embedded, {len(html) // 1024} kB)")


def main():
    for src, out, label in DOCS:
        build(src, out, label)
    build_tutorials()
    standalone()
    return 0


if __name__ == "__main__":
    sys.exit(main())
