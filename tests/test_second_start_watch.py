#!/usr/bin/env python3
"""The watch on the second start of the tab-by-tab fit.

The tab-by-tab stage is fitted a second time from a start without drift, and
that second fit is used only if it ends below the first.  Where the lines
move with temperature the second start is far off and used to creep for the
whole evaluation budget before being thrown away (ten minutes for one region
of real data).  ``_watched`` ends such a fit early.  What it must guarantee:

  1. a fit that creeps above the first fit's cost is stopped;
  2. a fit that is descending fast enough to get there is not;
  3. a fit that is already below is never stopped, however slowly it moves;
  4. the residuals pass through untouched, so a fit that is not stopped is
     exactly the fit it would be without the watch.

    python tests/test_second_start_watch.py

Exit status 0 when every check passes.
"""
from __future__ import annotations

import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from coalescent.fitting import _Hopeless, _watched                       # noqa: E402

PER_ITER, MAX_ITER, WINDOW = 5, 4000, 20
BLOCK = PER_ITER * WINDOW


def drive(costs, target):
    """Feed a sequence of costs through the watch; the evaluation at which
    it gave up, or None if it never did."""
    seq = iter(costs)

    def fun(_theta):
        c = next(seq)
        return np.array([np.sqrt(2.0 * c)])

    f = _watched(fun, target, PER_ITER, MAX_ITER, WINDOW)
    for n in range(1, len(costs) + 1):
        try:
            f(None)
        except _Hopeless:
            return n
    return None


def main():
    bad = []

    def check(name, ok, detail=""):
        print(f"{'PASS' if ok else 'FAIL'}  {name}{('  ' + detail) if detail else ''}")
        if not ok:
            bad.append(name)

    n = 40 * BLOCK
    # 1. creeping at 700 times the target: half a percent over the whole run
    creep = 700.0 * (1.0 - 0.005 * np.arange(n) / n)
    stop = drive(creep, 1.0)
    check("a fit creeping far above the target is stopped", stop is not None and stop <= 3 * BLOCK,
          f"(after {stop} evaluations of {n})")

    # 2. falling by a third every window from 700 times the target: it gets there
    fall = 700.0 * (2.0 / 3.0) ** (np.arange(n) / BLOCK)
    check("a fit falling fast enough is left alone", drive(np.maximum(fall, 0.5), 1.0) is None)

    # 2b. a plateau of one window followed by a drop must survive: two windows are needed
    plateau = np.concatenate([np.full(BLOCK + BLOCK // 2, 22.0), np.full(n, 0.99)])
    check("one flat window followed by a drop is left alone", drive(plateau, 1.0) is None)

    # 3. already below the target and hardly moving
    below = 0.9 * (1.0 - 1e-9 * np.arange(n))
    check("a fit below the target is never stopped", drive(below, 1.0) is None)

    # 4. the residuals come back as they are
    rng = np.random.default_rng(3)
    vecs = [rng.normal(size=7) for _ in range(50)]
    it = iter(vecs)
    f = _watched(lambda _t: next(it), 1e-30, PER_ITER, MAX_ITER, WINDOW)
    same = all(f(None) is v for v in vecs[:BLOCK - 1])
    check("the residuals pass through untouched", same)

    print("\nall checks passed" if not bad else f"\n{len(bad)} check(s) FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
