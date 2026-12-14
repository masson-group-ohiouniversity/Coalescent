#!/usr/bin/env python3
"""Coalescent.  `python coalescent.py` opens the interface; `python coalescent.py fit
config.json` runs an analysis from the command line.  --help on either."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coalescent                         # noqa: E402,F401  caps BLAS threads before numpy loads
from coalescent.__main__ import main      # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
