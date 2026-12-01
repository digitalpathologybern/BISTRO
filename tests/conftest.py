"""Test configuration: the BISTRO modules are imported from the working tree.

The tests run in process, on synthetic data, without network access.
"""
import os
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
for sub in ("utils", os.path.join("bin", "evaluation"), os.path.join("bin", "report")):
    path = os.path.join(REPO, sub)
    if path not in sys.path:
        sys.path.insert(0, path)

# One BLAS thread: the fits are tiny. The defaults below take effect only
# when numpy is not imported yet; otherwise set the variables in the shell
# (see "Running the tests" in the README).
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(var, "1")
os.environ.setdefault("MPLBACKEND", "Agg")
