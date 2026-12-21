# The fitter is a long chain of tiny linear-algebra calls (a few hundred
# points by a few dozen parameters).  OpenBLAS answers each one with a pool of
# one spin-waiting worker per core, and on a 10-core machine that made every
# fit 5-6 times SLOWER, not faster, while pegging the CPU at 800 %.  One
# thread is the right size for this workload; it has to be requested before
# numpy is imported, which is why this sits at the top of the package.
import os as _os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    _os.environ.setdefault(_v, "1")
del _os, _v

__version__ = "1.0.3"
