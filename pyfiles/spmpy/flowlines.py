"""
Flowlines and moraine tools: the Python versions of flowlines.m,
addflowlines.m, showflines.m, parhist.m and moraine.m from spm-3.5.3.

    flowlines(10)          # trace flowlines in output file 10, save flines.mat
    show('file', 10, 'flowlines')
    showflines()           # needs mmoraine.mat and CNpoints.mat
    parhist(10)            # needs mmoraine.mat
    moraine(10)            # needs mmoraine.mat and CNpoints.mat

flines.mat is read and written in the same layout as the MATLAB version (a
cell array of structs with x, y, z, bz, bf, time, dist, NBe and stop, plus
fnr), so the MATLAB and Python tools can read each other's files. In
Python a flowline is a Struct with those fields.

mmoraine.mat holds the moraine line (lx, ly) and CNpoints.mat the sample
points (xs, ys, N10s, dN10s), as for the MATLAB tools.
"""

from __future__ import annotations

import math
import os

import numpy as np
import scipy.io as sio

from .compat import inpolygon
from .inputs import Struct, load_spm, loadmat
from .outputs import load_output, load_particles

__all__ = ["flowlines", "trace_flowline", "load_flines", "save_flines",
           "addflowlines", "showflines", "parhist", "moraine"]

_FIELDS = ["x", "y", "z", "bz", "bf", "time", "dist", "NBe"]


def _interpstag(F, xx, yy, x0, y0, dx, dy):
    # bilinear interpolation of F at (xx, yy), where F(i,j) (1-based) is at
    # x = x0+(j-1)*dx, y = y0+(i-1)*dy. Points outside take the edge value.
    nr, nc = F.shape
    fj = (xx - x0) / dx + 1
    j0 = min(max(math.floor(fj), 1), nc - 1)
    wx = min(max(fj - j0, 0), 1)
    fi = (yy - y0) / dy + 1
    i0 = min(max(math.floor(fi), 1), nr - 1)
    wy = min(max(fi - i0, 0), 1)
    a = F[i0 - 1, j0 - 1]
    b = F[i0 - 1, j0]
    c = F[i0, j0 - 1]
    d = F[i0, j0]
    return (1 - wy) * ((1 - wx) * a + wx * b) + wy * ((1 - wx) * c + wx * d)


def trace_flowline(ni, nj, D, dx, dy, Xc, Yc, ti, minice=1.0, maxvisit=20):
    """Trace one flowline upstream from margin cell (ni, nj) (1-based row and
    column). D holds the output fields vx, vy, ice, massb and bmelt.
    Returns a Struct with x, y, z, bz, bf, time, dist, NBe and stop (why it
    ended: grid, noice, slow or stalled). Same steps as flowlines.m."""
    vx, vy, ice, massb, bmelt = D.vx, D.vy, D.ice, D.massb, D.bmelt
    ny, nx = ice.shape
    dd = 0.25 * (dx + dy)            # step size along flowline
    minvelo = 1e-8                   # minimum ice velocity
    Pspal_Be = 30                    # atoms/(g*yr)
    Lspal = 150                      # g/cm^2
    TBe = 1.378e6
    lambda_Be = math.log(2) / TBe
    rhoi = 0.9                       # density g/cm3

    L = {k: [] for k in _FIELDS}
    time = 0.0
    dist = 0.0
    hit = 1
    stop = "slow"
    visits = np.zeros((ny, nx))
    xx = Xc[ni - 1, nj - 1]
    yy = Yc[ni - 1, nj - 1]
    bz = 0.0
    bf = 0.0                         # surface
    NBe = 0.0
    for k, v in zip(_FIELDS, (xx, yy, ti[ni - 1, nj - 1] - bz, bz, bf, time, dist, NBe)):
        L[k].append(v)

    # cell midpoint velocities
    vxx = .5 * (vx[ni - 1, nj - 1] + vx[ni - 1, nj])
    vyy = .5 * (vy[ni - 1, nj - 1] + vy[ni, nj - 1])
    vv = math.sqrt(vxx ** 2 + vyy ** 2)
    if vv > minvelo:
        dt = dd / vv
        xx = xx - vxx * dt
        yy = yy - vyy * dt
        time = time + dt
        dist = dist + dd
        Pz = Pspal_Be * math.exp(-rhoi * 100 * bz / Lspal)
        NBe = NBe * math.exp(-dt * lambda_Be) + Pz * (1 - math.exp(-dt * lambda_Be)) / lambda_Be
    else:
        hit = -1

    while hit > 0:
        ni = math.ceil(yy / dy)
        nj = math.ceil(xx / dx)
        if ni > ny or nj > nx or ni < 1 or nj < 1:
            hit = -1
            stop = "grid"
        elif ice[ni - 1, nj - 1] < minice:
            hit = -1
            stop = "noice"
        elif visits[ni - 1, nj - 1] >= maxvisit:
            hit = -1
            stop = "stalled"
        else:
            visits[ni - 1, nj - 1] += 1
            h = ice[ni - 1, nj - 1]
            # update burial
            bz = bf * h
            vzz = (1 - bf) * massb[ni - 1, nj - 1] - bf * bmelt[ni - 1, nj - 1]
            bz = bz + vzz * dt
            if bz < 0:
                bz = 0.0
            elif bz > h:
                bz = h
            bf = bz / h if h > 1 else 0.0

            # velocities and ice surface, each from where it is defined
            vxx = _interpstag(vx, xx, yy, 0, dy / 2, dx, dy)
            vyy = _interpstag(vy, xx, yy, dx / 2, 0, dx, dy)
            hi = _interpstag(ti, xx, yy, dx / 2, dy / 2, dx, dy)

            for k, v in zip(_FIELDS, (xx, yy, hi - bz, bz, bf, time, dist, NBe)):
                L[k].append(v)

            vv = math.sqrt(vxx ** 2 + vyy ** 2)
            if vv > minvelo:
                dt = dd / vv
                xx = xx - vxx * dt
                yy = yy - vyy * dt
                time = time + dt
                dist = dist + dd
                Pz = Pspal_Be * math.exp(-rhoi * 100 * bz / Lspal)
                NBe = NBe * math.exp(-dt * lambda_Be) + Pz * (1 - math.exp(-dt * lambda_Be)) / lambda_Be
            else:
                hit = -1
                stop = "slow"
    out = Struct(**{k: np.array(v, float) for k, v in L.items()})
    out.stop = stop
    return out


def flowlines(fnr=None, case_dir=".", plot=True, verbose=False):
    """Trace flowlines upstream from every ice-margin cell of output file
    fnr, plot them and save them, with fnr, to flines.mat (flowlines.m).
    A flowline ends when it leaves the grid, reaches ice thinner than 1 m,
    ice slower than 1e-8 m/yr, or stalls (enters one cell more than 20
    times). Returns the list of flowlines."""
    if fnr is None:
        raise ValueError("flowlines: give the output file number, e.g. flowlines(10).")
    SPM = load_spm(case_dir)
    d = load_output(fnr, case_dir, SPM)
    dx, dy = float(SPM.mesh.dx), float(SPM.mesh.dy)
    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    ti = d.bed + d.ice + d.sediment
    Xc, Yc = np.meshgrid(np.arange(1, nx + 1) * dx - dx / 2, np.arange(1, ny + 1) * dy - dy / 2)

    # [mrow,mcol] = find(icemargin == 1): column-major order
    mcol, mrow = np.nonzero(d.icemargin.T == 1)
    flines = []
    nstop = {"grid": 0, "noice": 0, "slow": 0, "stalled": 0}
    for i, (r, c) in enumerate(zip(mrow + 1, mcol + 1), start=1):
        if verbose:
            print(i)
        f = trace_flowline(int(r), int(c), d, dx, dy, Xc, Yc, ti)
        nstop[f.stop] += 1
        flines.append(f)
    print(f"{len(flines)} flowlines ended: {nstop['grid']} left the grid, {nstop['noice']} "
          f"reached ice < 1 m, {nstop['slow']} slower than 1e-08 m/yr, {nstop['stalled']} stalled")
    save_flines(os.path.join(case_dir, "flines.mat"), flines, fnr)
    if plot:
        import matplotlib.pyplot as plt
        ax = plt.figure().add_subplot(projection="3d")
        for f in flines:
            ax.plot(f.x, f.y, f.z)
    return flines


def save_flines(path, flines, fnr):
    cell = np.empty((1, len(flines)), dtype=object)
    for i, f in enumerate(flines):
        s = {k: np.asarray(getattr(f, k), float).reshape(1, -1) for k in _FIELDS}
        s["stop"] = getattr(f, "stop", "")
        cell[0, i] = s
    sio.savemat(path, {"flines": cell, "fnr": float(fnr)})


def load_flines(case_dir=".", name="flines.mat", with_fnr=False):
    """flines.mat (written by MATLAB or Python) as a list of Structs; with
    with_fnr=True also the file number it was made from (None if absent)."""
    raw = sio.loadmat(os.path.join(case_dir, name), squeeze_me=True, struct_as_record=False)
    out = []
    for c in np.atleast_1d(raw["flines"]):
        f = Struct()
        for k in c._fieldnames:
            v = getattr(c, k)
            setattr(f, k, str(v) if isinstance(v, str) else np.atleast_1d(np.asarray(v, float)))
        out.append(f)
    if with_fnr:
        fnr = raw.get("fnr")
        return out, (None if fnr is None else int(np.asarray(fnr).item()))
    return out


def addflowlines(ax=None, case_dir="."):
    """Add the flowlines in flines.mat to a 3-D axis (addflowlines.m)."""
    if ax is None:
        import matplotlib.pyplot as plt
        ax = plt.gca()
    for f in load_flines(case_dir):
        ax.plot(f.x, f.y, f.z)
    return ax


def _moraine_polygon(lx, ly, dw):
    # a strip of half-width dw around the moraine line
    lx = np.asarray(lx, float).ravel()
    ly = np.asarray(ly, float).ravel()
    pp1x, pp1y, pp2x, pp2y = lx.copy(), ly.copy(), lx.copy(), ly.copy()
    nxv = nyv = 0.0
    for i in range(1, lx.size):
        ddx = lx[i] - lx[i - 1]
        ddy = ly[i] - ly[i - 1]
        dd = math.sqrt(ddx * ddx + ddy * ddy)
        nxv = -ddy / dd
        nyv = ddx / dd
        pp1x[i - 1] = lx[i - 1] + dw * nxv
        pp1y[i - 1] = ly[i - 1] + dw * nyv
        pp2x[i - 1] = lx[i - 1] - dw * nxv
        pp2y[i - 1] = ly[i - 1] - dw * nyv
    pp1x[-1] = lx[-1] + dw * nxv
    pp1y[-1] = ly[-1] + dw * nyv
    pp2x[-1] = lx[-1] - dw * nxv
    pp2y[-1] = ly[-1] - dw * nyv
    return np.r_[pp1x, pp2x[::-1]], np.r_[pp1y, pp2y[::-1]]


def showflines(lims=None, case_dir="."):
    """Plot the flowlines in flines.mat, pick those that pass near the
    surface (bz < 10 m) through the moraine polygon, and plot their 10Be
    (showflines.m). lims: dict with dw (half-width of the polygon, default
    50 m) and save (True to save flowlines.png, selected_lines.png and
    Cosmo.png; MATLAB saved .fig). Returns the indices (0-based) of the
    selected flowlines."""
    import matplotlib.pyplot as plt
    lims = dict(lims or {})
    save = lims.get("save", False)
    dw = lims.get("dw", 50)
    flines = load_flines(case_dir)
    mm = loadmat(os.path.join(case_dir, "mmoraine.mat"))
    lx = np.asarray(mm["lx"], float).ravel()
    ly = np.asarray(mm["ly"], float).ravel()
    x0, y0 = lx[0], ly[0]
    ppx, ppy = _moraine_polygon(lx, ly, dw)

    mor, mi = [], {}
    for i, f in enumerate(flines):
        inside = inpolygon(f.x, f.y, ppx, ppy)
        I = np.nonzero(inside)[0]
        if I.size > 1 and np.any(f.bz[I] < 10):
            mor.append(i)
            mi[i] = np.nonzero(inside & (f.bz < 10))[0]
    print(f"showflines: {len(mor)} of {len(flines)} flowlines pass near the surface "
          f"(bz < 10 m) through the polygon (dw = {dw:g} m)")
    if not mor:
        print("Warning: No flowline passes near the surface through the polygon, so the "
              "selected-lines and NBe figures will be empty. Check mmoraine.mat, try a larger "
              "lims['dw'], or rerun flowlines for a later file.")

    fig1 = plt.figure()
    ax = fig1.add_subplot(projection="3d")
    for f in flines:
        ax.plot(f.x, f.y, f.z)
    ax.view_init(elev=20, azim=40 - 90)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_zlabel("z (m)")
    if save:
        fig1.savefig(os.path.join(case_dir, "flowlines.png"))

    fig2 = plt.figure()
    ax = fig2.add_subplot()
    for f in flines:
        ax.plot(f.x, f.y, color="k", linewidth=.5)
    for i in mor:
        ax.plot(flines[i].x, flines[i].y, color="b", linewidth=1)
    ax.plot(ppx, ppy, color="r", linewidth=2)
    cn = loadmat(os.path.join(case_dir, "CNpoints.mat"))
    ax.plot(np.ravel(cn["xs"]), np.ravel(cn["ys"]), ".m", markersize=20)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    if save:
        fig2.savefig(os.path.join(case_dir, "selected_lines.png"))

    if not mor:
        return mor
    fig3 = plt.figure()
    ax = fig3.add_subplot()
    for i in mor:
        f = flines[i]
        nmin = int(np.argmin(np.sqrt((f.x - x0) ** 2 + (f.y - y0) ** 2)))
        ldist = f.dist - f.dist[nmin]
        ax.plot(ldist[mi[i]], f.NBe[mi[i]], color="b")
    ax.set_xlabel("Distance in polygon (m)")
    ax.set_ylabel("NBe atoms/gram")
    if save:
        fig3.savefig(os.path.join(case_dir, "Cosmo.png"))
    return mor


def _save_jpg(fig, case_dir, fnr):
    d = os.path.join(case_dir, "flic")
    os.makedirs(d, exist_ok=True)
    fig.savefig(os.path.join(d, f"flic{int(fnr):04d}.jpg"), dpi=100, pil_kwargs={"quality": 90})


def parhist(fnr, jpg=0, lims=None, case_dir="."):
    """Flowlines and particle 10Be (N10) in a section along the moraine in
    mmoraine.mat (parhist.m). Reuses flines.mat if it was made for file fnr
    after the output file was written; otherwise traces the flowlines.
    lims: dict with section ([ymin, ymax, zmin, zmax]), N10 ([min, max]) and
    dw (half-width of the moraine polygon, default 100 m). Returns zp."""
    import matplotlib.pyplot as plt
    lims = dict(lims or {})
    fl = os.path.join(case_dir, "flines.mat")
    fo = os.path.join(case_dir, "output", f"output{fnr}.dat")
    reuse = False
    if os.path.exists(fl) and os.path.exists(fo) and os.path.getmtime(fl) >= os.path.getmtime(fo):
        _, ffnr = load_flines(case_dir, with_fnr=True)
        reuse = ffnr is not None and ffnr == fnr
    if reuse:
        print("parhist: using flowlines in flines.mat")
    else:
        flowlines(fnr, case_dir, plot=False)

    fig = plt.figure(figsize=(12, 7))
    mm = loadmat(os.path.join(case_dir, "mmoraine.mat"))
    p = load_particles(fnr, case_dir)
    dw = lims.get("dw", 100)
    ppx, ppy = _moraine_polygon(mm["lx"], mm["ly"], dw)

    ax = fig.add_axes([.1, .1, .8, .8])
    for f in load_flines(case_dir):
        I = inpolygon(f.x, f.y, ppx, ppy)
        if np.any(f.bf[I] < 0.05):
            ax.plot(f.y, f.z, color="k", linewidth=1)

    II = inpolygon(p.xp, p.yp, ppx, ppy)
    C = p.N10[II]
    if "N10" in lims:
        crange = lims["N10"]
    else:
        lo = min(np.r_[C, 0].min(), 0)
        crange = (lo, max(np.r_[C, lo + 1].max(), lo + 1))
    sc = ax.scatter(p.yp[II], p.zp[II], s=1, c=C, cmap="jet", vmin=crange[0], vmax=crange[1])
    fig.colorbar(sc, ax=ax)
    if "section" in lims:
        ax.axis(lims["section"])
    ax.set_xlabel("distance (m)")
    ax.set_ylabel("elevation (m)")
    if jpg:
        _save_jpg(fig, case_dir, fnr)
    return p.zp


def moraine(fnr, jpg=0, lims=None, case_dir="."):
    """Map the particles and the moraine polygon, and plot particle 10Be
    (N10) along the moraine (moraine.m). Needs mmoraine.mat and CNpoints.mat.
    lims: dict with map ([xmin, xmax, ymin, ymax]), profile
    ([ymin, ymax, Nmin, Nmax], N10 in thousands), N10 ([min, max]) and dw
    (half-width of the moraine polygon, default 100 m). Saves
    ./figs/moraine<fnr>.png (MATLAB saved .fig). Returns zp."""
    from .plots import show, load_cmap, cmap_rgb
    lims = dict(lims or {})
    pcol1 = (.8, .4, .4)
    pcol2 = (.5, .5, .5)
    ice, bed = show("file", fnr, "withice", "view", (0, 90), "nocbar", "noclose", case_dir=case_dir)
    import matplotlib.pyplot as plt
    fig = plt.gcf()
    fig.set_size_inches(14, 8)
    ax = fig.axes[0]
    ax.set_position([.05, .1, .4, .8])

    mm = loadmat(os.path.join(case_dir, "mmoraine.mat"))
    p = load_particles(fnr, case_dir)
    dw = lims.get("dw", 100)
    ppx, ppy = _moraine_polygon(mm["lx"], mm["ly"], dw)
    inpol = inpolygon(p.xp, p.yp, ppx, ppy)
    I = inpol & (p.bf < .1)
    II = inpol

    if "map" in lims:
        mw = lims["map"]
    else:
        pad = 0.5 * max(ppx.max() - ppx.min(), ppy.max() - ppy.min())
        mw = [ppx.min() - pad, ppx.max() + pad, ppy.min() - pad, ppy.max() + pad]
    ax.set_xlim(mw[0], mw[1])
    ax.set_ylim(mw[2], mw[3])

    # draw particles and samples just above the highest point of the surface
    ztop = float(np.max(bed + np.where(ice > 10, ice, 0))) + 100
    ax.plot(p.xp, p.yp, np.full(p.xp.size, ztop), ".", color=pcol2, markersize=2)
    ax.plot(p.xp[I], p.yp[I], np.full(int(I.sum()), ztop), ".", color=pcol1, markersize=2)
    cn = loadmat(os.path.join(case_dir, "CNpoints.mat"))
    xs, ys = np.ravel(cn["xs"]), np.ravel(cn["ys"])
    ax.plot(xs, ys, np.full(xs.size, ztop + 100), "db", markersize=10)

    a2 = fig.add_axes([.5, .5, .4, .4])
    a2.plot(p.yp[I], 1e-3 * p.N10[I], ".", color=pcol1, markersize=5)
    if "profile" in lims:
        a2.axis(lims["profile"])
    a2.set_xlabel("distance (m)")
    a2.set_ylabel("N10 (x1000)")
    a2.errorbar(ys, 1e-3 * np.ravel(cn["N10s"]), 1e-3 * np.ravel(cn["dN10s"]), fmt=".b")
    a2.plot(ys, 1e-3 * np.ravel(cn["N10s"]), "db", markersize=10)

    a3 = fig.add_axes([.5, .05, .4, .4])
    if "N10" in lims:
        N10min, N10max = lims["N10"]
    else:
        N10min = min(np.r_[p.N10[II], 0].min(), 0)
        N10max = max(np.r_[p.N10[II], N10min + 1].max(), N10min + 1)
    C = (p.N10[II] - N10min) / (N10max - N10min) + 4
    a3.scatter(p.yp[II], p.zp[II], s=1, c=cmap_rgb(np.clip(C, 0, 5), load_cmap("cmap-himal", case_dir)))
    a3.set_xlabel("distance (m)")
    a3.set_ylabel("elevation (m)")

    if jpg:
        _save_jpg(fig, case_dir, fnr)
    os.makedirs(os.path.join(case_dir, "figs"), exist_ok=True)
    fig.savefig(os.path.join(case_dir, "figs", f"moraine{int(fnr):04d}.png"))
    return p.zp
