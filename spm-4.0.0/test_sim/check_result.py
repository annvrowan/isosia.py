"""
check_result.py (test_sim) for spm-4.0.0

Compares this test run with the reference run (expected/tseries.dat): run it
after spm has finished.

    python check_result.py
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import spmpy
except ImportError:                      # not installed: use ../pyfiles
    sys.path.insert(0, os.path.join(HERE, "..", "pyfiles"))
    import spmpy

sys.exit(0 if spmpy.check_result(HERE) else 1)
