"""
Reading spm's output: the Python versions of loaddata.m, loadparticles.m
and status.m from spm-3.5.3, and readers for status.dat and tseries.dat.

The MATLAB scripts load into the workspace as loose variables (bed, ice,
vx ...). Here each reader returns a Struct instead:

    d = load_output(12)        # fnr = 12; loaddata;
    d.bed, d.ice, d.vx
    p = load_particles(12)     # fnr = 12; loadparticles;
    ts = load_tseries()        # load('output/tseries.dat'); column k is ts[:, k-1]

Grids come back as (ny, nx) arrays oriented as in MATLAB (vx is ny x nx+1,
vy is ny+1 x nx). Fields spm writes as int (hydro, particles, icemargin)
come back as floats, as MATLAB's fread returns them.
"""

from __future__ import annotations

import datetime as _dt
import os
import time as _time

import numpy as np

from .compat import num2str
from .inputs import Struct, load_spm

__all__ = ["OUTPUT_FIELDS", "PARTICLE_FIELDS", "TSERIES_COLUMNS", "load_output",
           "loaddata", "load_particles", "loadparticles", "read_status",
           "load_tseries", "latest_fnr", "resolve_fnr", "status"]

# (name, type, shape, description) in file order, as in loaddata.m and
# write_output in inout.c. shape: c = (ny, nx), x = (ny, nx+1), y = (ny+1, nx)
OUTPUT_FIELDS = [
    ("xc", "d", "c", "cell x coordinate (m)"),
    ("yc", "d", "c", "cell y coordinate (m)"),
    ("bed", "d", "c", "bed elevation (m)"),
    ("ice", "d", "c", "ice thickness (m)"),
    ("bslope", "d", "c", "bed slope (-)"),
    ("hydro", "i", "c", "hydrology flag (ad hoc)"),
    ("slidingslope", "d", "c", "bed slope in direction of sliding (-)"),
    ("ssedi", "d", "c", "surface sediment thickness (m)"),
    ("bsedi", "d", "c", "basal-ice sediment thickness (m)"),
    ("msedi", "d", "c", "mid-ice sediment thickness (m)"),
    ("sN10", "d", "c", "10Be in surface debris; divided by (ssedi + 1e-3) as in loaddata.m"),
    ("particles", "i", "c", "number of particles in cell"),
    ("sediment", "d", "c", "sediment thickness (m)"),
    ("tn", "d", "c", "ice pressure normal to bed (m)"),
    ("te", "d", "c", "effective pressure (m)"),
    ("ts", "d", "c", "basal shear stress (m)"),
    ("sliding", "d", "c", "sliding speed (m/y)"),
    ("deformation", "d", "c", "ice deformation speed (m/y)"),
    ("td2", "d", "c", "square of deviatoric stress (m2)"),
    ("bmelt", "d", "c", "basal melting rate (m/y)"),
    ("quarrying", "d", "c", "total quarrying (m)"),
    ("accrate", "d", "c", "ice accumulation rate (m/y)"),
    ("massb", "d", "c", "effective mass balance (m/y)"),
    ("oro", "d", "c", "ad hoc"),
    ("precip", "d", "c", "ad hoc"),
    ("weathering", "d", "c", "total erosion by weathering (m)"),
    ("abrasion", "d", "c", "total erosion by abrasion (m)"),
    ("isostasy", "d", "c", "isostatic uplift/subsidence (m)"),
    ("periglacial", "d", "c", "total erosion by frost scattering (m)"),
    ("Ts", "d", "c", "surface temperature in cell (C)"),
    ("hillslope", "d", "c", "total erosion by hillslope processes (m)"),
    ("Ta", "d", "c", "Atmospheric temperature (C)"),
    ("Tb", "d", "c", "Basal temperature (C)"),
    ("sfac", "d", "c", "Sliding fraction (-)"),
    ("icemargin", "i", "c", "ice margin flag"),
    ("Ac", "d", "c", "Melt water channel crosssectional area (m2)"),
    ("Kgw", "d", "c", "thickness of water sheet (m)"),
    ("qw", "d", "c", "water flux (m2/s)"),
    ("afac", "d", "c", "longitudinal stress (m)"),
    ("water", "d", "c", "water input (m)"),
    ("Pw", "d", "c", "water pressure (m)"),
    ("SLf", "d", "c", "bed contact fraction (-)"),
    ("mw", "d", "c", "ad hoc"),
    ("sxx", "d", "c", "ad hoc"),
    ("sxy", "d", "c", "ad hoc"),
    ("syy", "d", "c", "ad hoc"),
    ("dsxxdx", "d", "c", "ad hoc"),
    ("dsxydx", "d", "c", "ad hoc"),
    ("dsyydx", "d", "c", "ad hoc"),
    ("dsxxdy", "d", "c", "ad hoc"),
    ("dsxydy", "d", "c", "ad hoc"),
    ("dsyydy", "d", "c", "ad hoc"),
    ("vx", "d", "x", "x velocity (m/y)"),
    ("vy", "d", "y", "y velocity (m/y)"),
    ("vxres", "d", "x", "x velocity residual (m/y)"),
    ("vyres", "d", "y", "y velocity residual (m/y)"),
]

PARTICLE_FIELDS = ["xp", "yp", "zp", "bf", "sedi", "N10", "bx", "by",
                   "birthday", "age", "dl", "vx", "vy", "vz", "erate"]

# columns of output/tseries.dat (1-based, as in the user guide, section 8)
TSERIES_COLUMNS = {
    1: "time (yr)", 2: "time step dt (yr)", 3: "mean ice thickness (m)",
    4: "mean velocity iterations", 5: "max depth-averaged ice speed (m/yr)",
    6: "mean periglacial erosion rate (m/yr)", 7: "mean periglacial sediment flux",
    8: "mean hillslope sediment flux", 9: "mean quarrying rate (m/yr)",
    10: "sea-level temperature (C)", 11: "unused (0)",
    12: "cumulative mean ice from mass balance (m)", 13: "mean stress iterations",
    14: "mean fluvial sediment flux", 15: "ice-covered cells",
    16: "mean bed elevation (m)", 17: "min bed elevation (m)",
    18: "max bed elevation (m)", 19: "mean hillslope erosion rate (m/yr)",
    20: "mean landslide erosion rate (m/yr)", 21: "mean abrasion rate (m/yr)",
    22: "mean isostatic displacement (m)", 23: "mean sediment thickness (m)",
    24: "hydrology iterations (0)", 25: "mean effective pressure under ice (m)",
    26: "unused (0)", 27: "unused (0)", 28: "mean weathering rate (m/yr)",
    29: "total particles", 30: "active particles", 31: "inactive particles",
}


# ---------------------------------------------------------------------------
# status.dat and file numbers
# ---------------------------------------------------------------------------
def read_status(case_dir="."):
    """status.dat as a dict: time (yr), percent done, filenr (latest file)."""
    st = np.loadtxt(os.path.join(case_dir, "status.dat"), ndmin=1)
    return {"time": float(st[0]), "percent": float(st[1]), "filenr": int(st[2])}


def latest_fnr(case_dir="."):
    """Number of the latest output file, from status.dat."""
    return read_status(case_dir)["filenr"]


def resolve_fnr(fnr, case_dir=".", allow_input=True):
    """The file-number check of show.m and hypsometry.m: a number up to the
    latest file, -1 for the input (where allowed), or 'latest'."""
    if isinstance(fnr, str) or fnr != 0:
        latest = latest_fnr(case_dir)
        if isinstance(fnr, str):
            if fnr != "latest":
                raise ValueError(f"Unknown file '{fnr}'; give a file number or 'latest'.")
            print(f"fnr = {latest}")
            return latest
        if fnr > latest or fnr < (-1 if allow_input else 0) or fnr != round(fnr):
            raise ValueError(f"Invalid file number {fnr:g}: the latest output file is {latest}.")
    return int(fnr)


# ---------------------------------------------------------------------------
# loaddata.m / loadparticles.m
# ---------------------------------------------------------------------------
def load_output(fnr, case_dir=".", SPM=None):
    """Read output/output<fnr>.dat (loaddata.m). fnr may be 'latest'.

    Returns a Struct with one field per entry in OUTPUT_FIELDS, plus fnr, nx
    and ny. As in loaddata.m, sN10 is divided by (ssedi + 1e-3)."""
    if SPM is None:
        SPM = load_spm(case_dir)
    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    if isinstance(fnr, str):
        fnr = resolve_fnr(fnr, case_dir)
    fnr = int(fnr)
    shapes = {"c": (ny, nx), "x": (ny, nx + 1), "y": (ny + 1, nx)}
    path = os.path.join(case_dir, "output", f"output{fnr}.dat")
    with open(path, "rb") as fh:
        raw = fh.read()
    need = sum(int(np.prod(shapes[s])) * (8 if t == "d" else 4) for _, t, s, _ in OUTPUT_FIELDS)
    if len(raw) != need:
        raise IOError(f"{path} has {len(raw)} bytes, but a {ny} x {nx} grid needs {need}. "
                      "Is input/SPM.mat from this run, and has spm finished writing the file?")
    out = Struct(fnr=fnr, nx=nx, ny=ny)
    off = 0
    for name, t, s, _ in OUTPUT_FIELDS:
        shp = shapes[s]
        n = int(np.prod(shp))
        a = np.frombuffer(raw, dtype="<f8" if t == "d" else "<i4", count=n, offset=off)
        off += n * a.itemsize
        setattr(out, name, a.astype(float).reshape(shp, order="F"))
    out.sN10 = out.sN10 / (out.ssedi + 1e-3)
    return out


loaddata = load_output


def load_particles(fnr, case_dir="."):
    """Read output/particles<fnr>.dat (loadparticles.m): npa and the 15
    per-particle vectors xp, yp, zp, bf, sedi, N10, bx, by, birthday, age,
    dl, vx, vy, vz, erate. The count is a 4-byte int, as spm writes it."""
    if isinstance(fnr, str):
        fnr = resolve_fnr(fnr, case_dir)
    fnr = int(fnr)
    path = os.path.join(case_dir, "output", f"particles{fnr}.dat")
    with open(path, "rb") as fh:
        raw = fh.read()
    npa = int(np.frombuffer(raw, "<i4", 1, 0)[0])
    if len(raw) != 4 + 15 * 8 * npa:
        raise IOError(f"{path}: {len(raw)} bytes, expected {4 + 15 * 8 * npa} for {npa} particles")
    out = Struct(fnr=fnr, npa=npa)
    off = 4
    for name in PARTICLE_FIELDS:
        setattr(out, name, np.frombuffer(raw, "<f8", npa, off).copy())
        off += 8 * npa
    return out


loadparticles = load_particles


def load_tseries(case_dir="."):
    """output/tseries.dat as an (nrows, 31) array. Column k (1-based, as in
    the user guide and the MATLAB scripts) is ts[:, k-1]; see TSERIES_COLUMNS."""
    return np.loadtxt(os.path.join(case_dir, "output", "tseries.dat"), ndmin=2)


# ---------------------------------------------------------------------------
# status.m
# ---------------------------------------------------------------------------
def _mtime(path):
    try:
        return os.path.getmtime(path)
    except OSError:
        return None


def _datestr(t):
    return _dt.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M")


def status(case_dir="."):
    """Report how far the run in case_dir has got (status.m): model time, %
    done and latest file (from status.dat), the speed and an estimated
    finish time (from the times the output files were written), and health
    checks on output/tseries.dat. It only reads files."""
    st = np.loadtxt(os.path.join(case_dir, "status.dat"), ndmin=1)
    print(" ")
    print(f"Status: time = {num2str(st[0])}, {num2str(st[1])}% done, filenr = {num2str(st[2])}")

    # run settings, from input/mesh.input as spm reads them (line 7 maxtime,
    # line 8 filetime, line 13 nmoni)
    maxtime = filetime = nmoni = np.nan
    mp = os.path.join(case_dir, "input", "mesh.input")
    if os.path.exists(mp):
        m = np.loadtxt(mp, ndmin=1)
        if m.size >= 13:
            maxtime, filetime, nmoni = m[6], m[7], m[12]
    if np.isnan(maxtime) and st[1] > 0:
        maxtime = 100 * st[0] / st[1]

    # latest model time: tseries.dat is written more often than status.dat
    tdata = np.zeros((0, 3))
    tp = os.path.join(case_dir, "output", "tseries.dat")
    if os.path.exists(tp) and os.path.getsize(tp) > 0:
        tdata = np.loadtxt(tp, ndmin=2)
    tnow = tdata[-1, 0] if tdata.shape[0] else st[0]

    # speed and ETA from file modification times (seconds -> hours)
    fl = int(st[2])
    d0 = _mtime(os.path.join(case_dir, "output", "output0.dat"))
    dl = _mtime(os.path.join(case_dir, "output", f"output{fl}.dat"))
    dts = _mtime(tp)
    if dts is not None:
        tlast, tlastt = dts, tnow
    elif dl is not None:
        tlast, tlastt = dl, st[0]
    else:
        tlast = tlastt = np.nan

    if d0 is not None and not np.isnan(tlast) and tlast > d0:
        speed = tlastt / ((tlast - d0) / 3600)          # model yr per hour, whole run
        msg = f"Speed: {speed:.4g} model yr per hour (whole run)"
        if fl >= 2 and not np.isnan(filetime):
            dp = _mtime(os.path.join(case_dir, "output", f"output{fl - 1}.dat"))
            if dp is not None and dl is not None and dl > dp:
                rspeed = filetime / ((dl - dp) / 3600)
                msg += f", {rspeed:.4g} over the last output interval"
                speed = rspeed
        print(msg)

        now = _time.time()
        idle = (now - tlast) / 3600                     # hours since the run last wrote
        lastdt = tdata[-1, 1] if tdata.shape[0] else 0.0
        if np.isnan(nmoni):
            nmoni = 1
        finished = (not np.isnan(maxtime)) and (maxtime - tnow <= 1.5 * nmoni * lastdt)
        if finished:
            print(f"Run has reached maxtime ({num2str(maxtime)} yr); last written {_datestr(tlast)}.")
        elif not np.isnan(maxtime):
            eta = tlast + (maxtime - tnow) / speed * 3600
            if eta > now:
                print(f"ETA: {_datestr(eta)} ({(eta - now) / 3600:.1f} h from now, "
                      f"{maxtime - tnow:.4g} model yr to go)")
            else:
                print(f"ETA: overdue (expected {_datestr(eta)}, {maxtime - tnow:.4g} model yr to go)")
        # stalled: nothing written for much longer than an output interval takes
        if not np.isnan(filetime) and not finished:
            expect = filetime / speed                   # hours per output interval
            if idle > max(3 * expect, 0.25):
                print(f"WARNING: no file written for {idle:.1f} h (an output interval takes "
                      f"about {expect:.2g} h). The run may have stopped.")
    else:
        print("Speed: not enough output yet to estimate.")

    # health checks on tseries.dat (columns: 1 time, 2 dt, 3 mean ice thickness)
    nr = tdata.shape[0]
    if nr < 2:
        print("Health: not enough tseries.dat rows yet.")
        print(" ")
        return
    nw = max(5, min(10, nr // 4))                      # rows in the recent window
    ok = True
    print(f"Health: time step dt = {tdata[-1, 1]:.4g} yr, mean ice = {tdata[-1, 2]:.4g} m "
          f"({nr} tseries rows)")

    bad = ~np.all(np.isfinite(tdata), axis=0)
    if bad.any():
        ok = False
        first = int(np.nonzero(~np.all(np.isfinite(tdata), axis=1))[0][0])
        cols = " ".join(str(c + 1) for c in np.nonzero(bad)[0])
        print(f"WARNING: NaN or Inf in tseries.dat from time {num2str(tdata[first, 0])}, columns {cols}")

    dt = tdata[:, 1]
    rec = dt[max(0, nr - nw):]
    if nr >= nw and np.all(np.diff(rec) < 0) and rec[-1] < 0.8 * rec[0]:
        ok = False
        print(f"WARNING: dt has decreased in each of the last {nw} rows "
              f"({rec[0]:.3g} -> {rec[-1]:.3g} yr)")
    if dt[-1] < 0.1 * np.median(dt):
        ok = False
        print(f"WARNING: dt = {dt[-1]:.3g} yr is below 10% of its median ({np.median(dt):.3g} yr)")

    H = tdata[:, 2]
    Hold = H[max(0, nr - nw)]
    Hnew = H[-1]
    if H.max() > 1 and Hnew < 0.1 * H.max():
        ok = False
        print(f"WARNING: mean ice has collapsed to {Hnew:.3g} m (peak {H.max():.3g} m)")
    if Hold > 1 and Hnew > 2 * Hold:
        ok = False
        print(f"WARNING: mean ice more than doubled over the last {nw} rows ({Hold:.3g} -> {Hnew:.3g} m)")
    if Hold > 1 and Hnew < 0.5 * Hold:
        ok = False
        print(f"WARNING: mean ice more than halved over the last {nw} rows ({Hold:.3g} -> {Hnew:.3g} m)")

    if ok:
        print("Health: no problems found.")
    print(" ")
