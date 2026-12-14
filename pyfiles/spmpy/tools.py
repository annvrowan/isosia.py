"""
check_result (test_sim/check_result.m) and compare_inputs.
"""

import os


def check_result(case_dir="."):
    """Compare a test_sim run with the reference run (check_result.m): the
    mean ice thickness at the end of the run against expected/tseries.dat,
    within 1%. Returns True if it matches."""
    import numpy as np
    from .outputs import load_tseries
    new = load_tseries(case_dir)
    ref = np.loadtxt(os.path.join(case_dir, "expected", "tseries.dat"), ndmin=2)
    t = ref[-1, 0]
    x, y = new[:, 0], new[:, 2]
    if t <= x[-1] and t >= x[0]:
        newice = float(np.interp(t, x, y))
    else:                                   # interp1(...,'linear','extrap')
        k = -2 if t > x[-1] else 0
        newice = float(y[k] + (t - x[k]) * (y[k + 1] - y[k]) / (x[k + 1] - x[k]))
    refice = ref[-1, 2]
    d = 100 * (newice - refice) / refice
    print(f"Mean ice thickness at {t:.0f} yr: {newice:.3f} m (reference {refice:.3f} m), "
          f"difference {d:.2f}%")
    if abs(d) < 1:
        print("OK: the run matches the reference.")
        return True
    print("Check: the run differs from the reference by more than 1%. Check the build and "
          "that ./input was written by this folder's template.")
    return False


def compare_inputs(a, b):
    """Compare the .input files of two input folders byte for byte; for
    binary files that differ, report the largest difference."""
    import numpy as np
    names = sorted(set(f for f in os.listdir(a) if f.endswith(".input")) |
                   set(f for f in os.listdir(b) if f.endswith(".input")))
    same = True
    for n in names:
        pa, pb = os.path.join(a, n), os.path.join(b, n)
        if not (os.path.exists(pa) and os.path.exists(pb)):
            print(f"{n}: only in {a if os.path.exists(pa) else b}")
            same = False
            continue
        ba, bb = open(pa, "rb").read(), open(pb, "rb").read()
        if ba == bb:
            print(f"{n}: identical")
            continue
        same = False
        msg = f"{n}: differs ({len(ba)} and {len(bb)} bytes)"
        if n == "meshdata.input" and len(ba) == len(bb):
            # 13 grids: bed ice sedi precip include(int) mrate fixflag(int) phi CNprod atten Ka Kq Cs
            names13 = ["bed", "ice", "sedi", "precip", "include", "mrate", "fixflag", "phi",
                       "CNprod", "atten", "Ka", "Kq", "Cs"]
            ints = {"include", "fixflag"}
            n_cells = len(ba) // (11 * 8 + 2 * 4)
            off = 0
            parts = []
            for g in names13:
                w = 4 if g in ints else 8
                dt = "<i4" if g in ints else "<f8"
                xa = np.frombuffer(ba, dt, n_cells, off).astype(float)
                xb = np.frombuffer(bb, dt, n_cells, off).astype(float)
                off += w * n_cells
                k = int(np.sum(xa != xb))
                if k:
                    parts.append(f"{g}: {k} cells, max difference {np.nanmax(np.abs(xa - xb)):.3g}")
            msg += "; " + "; ".join(parts)
        print(msg)
    return same
