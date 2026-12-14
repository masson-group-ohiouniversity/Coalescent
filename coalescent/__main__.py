"""Coalescent -- activation parameters from variable-temperature NMR lineshapes.

    python coalescent.py                       # the graphical interface, http://127.0.0.1:8765/
    python coalescent.py --port 9000 --no-browser
    python coalescent.py --stop                # shut down a running copy
    python coalescent.py fit config.json       # command-line analysis; `fit --help` for its options
    python coalescent.py fit --example         # print a starter configuration

`python -m coalescent` does the same from the repository root.
"""
from __future__ import annotations

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)           # webapp/ sits beside the package


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "fit":
        from .cli import main as fit_main
        return fit_main(argv[1:])
    ap = argparse.ArgumentParser(prog="coalescent.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--stop", action="store_true",
                    help="shut down an instance already running on --port")
    a = ap.parse_args(argv)
    from webapp.server import serve, stop
    return stop(a.port) if a.stop else serve(a.port, not a.no_browser)


if __name__ == "__main__":
    sys.exit(main())
