"""
Checks for spmpy that need neither MATLAB nor a built spm. Run from
spm-4.0.0 with
    python -m pytest pyfiles/tests      (or: python pyfiles/tests/test_spmpy.py)
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "pyfiles"))
import spmpy  # noqa: E402

TEST_SIM = os.path.join(ROOT, "test_sim")
INPUTS = ["flexprop", "fprop", "hprop", "hwprop", "iprop", "mesh", "mprop", "parprop", "meshdata"]


def _read(p):
    with open(p, "rb") as f:
        return f.read()


def test_write_reproduces_test_sim_inputs():
    """write() from test_sim/input/SPM.mat gives the shipped files, byte for byte."""
    SPM = spmpy.load_spm(TEST_SIM)
    with tempfile.TemporaryDirectory() as d:
        os.mkdir(os.path.join(d, "input"))
        spmpy.write(SPM, d)
        for n in INPUTS:
            a = _read(os.path.join(TEST_SIM, "input", n + ".input"))
            b = _read(os.path.join(d, "input", n + ".input"))
            assert a == b, n + ".input differs"


def test_template_reproduces_test_sim_inputs():
    """test_sim/template.py writes the shipped files; the interpolated bed
    agrees to 1e-11 m."""
    with tempfile.TemporaryDirectory() as d:
        shutil.copy(os.path.join(TEST_SIM, "template.py"), d)
        shutil.copy(os.path.join(TEST_SIM, "synthetic_fluvial.mat"), d)
        os.mkdir(os.path.join(d, "input"))
        g = {"__file__": os.path.join(d, "template.py"), "__name__": "__main__"}
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                exec(compile(open(g["__file__"]).read(), g["__file__"], "exec"), g)
        finally:
            spmpy.set_compat("matlab")
        for n in INPUTS[:-1]:
            assert _read(os.path.join(TEST_SIM, "input", n + ".input")) == \
                _read(os.path.join(d, "input", n + ".input")), n + ".input differs"
        a = np.fromfile(os.path.join(TEST_SIM, "input", "meshdata.input"), "<u1")
        b = np.fromfile(os.path.join(d, "input", "meshdata.input"), "<u1")
        nc = 80 * 40
        assert a.size == b.size
        assert np.array_equal(a[nc * 8:], b[nc * 8:]), "meshdata.input differs after the bed"
        bed_a = a[:nc * 8].view("<f8")
        bed_b = b[:nc * 8].view("<f8")
        assert np.max(np.abs(bed_a - bed_b)) < 1e-11


def test_linspace_and_sum():
    assert spmpy.linspace(0, 1, 5).tolist() == [0, 0.25, 0.5, 0.75, 1]
    x = spmpy.linspace(-16, 16, 200)
    assert x[0] == -16 and x[-1] == 16 and x.size == 200
    v = np.array([0.1] * 10)
    s = 0.0
    for e in v:
        s += e
    assert spmpy.msum(v, like="octave") == s


def test_setup_defaults():
    S = spmpy.setup(40e3, 20e3, 80, 40)
    assert S.mesh.dx == 500 and S.mesh.hmin == 500
    assert S.data.bed.shape == (40, 80)
    assert (S.iprop.ifac, S.iprop.sfac, S.iprop.vbfac) == (0.1, 0.3, 0.1)


def test_output_readers_if_run():
    """If test_sim has been run, the latest output file and tseries.dat load."""
    if not os.path.exists(os.path.join(TEST_SIM, "status.dat")):
        return
    with contextlib.redirect_stdout(io.StringIO()):
        d = spmpy.load_output("latest", TEST_SIM)
    assert d.bed.shape == (40, 80) and d.vx.shape == (40, 81) and d.vy.shape == (41, 80)
    assert spmpy.load_tseries(TEST_SIM).shape[1] == 31


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_") and callable(f):
            f()
            print("ok  ", name)
