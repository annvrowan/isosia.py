"""
Plotting spm output with matplotlib: the Python versions of show.m and the
tools in mfiles/plotting (movieframe, hypsometry, makecmap, interpcol,
makenodelist) from spm-3.5.3. The flowline and moraine tools are in
flowlines.py.

The MATLAB options work in two ways. Either as in MATLAB:

    show('file', 'latest', 'data', 'ice', 'withice')
    show('frame', 'file', 10, 'data', 'sliding', 'view', [0, 90])
    show('time')

or as keyword arguments:

    show(fnr='latest', data='ice', withice=True)

Every function takes case_dir (default "."), the run folder that holds
input/, output/ and status.dat: the folder you would cd to in MATLAB.

Rendering: matplotlib's 3-D surfaces stand in for MATLAB's surf. Colours,
colour scaling and blending follow the MATLAB code. MATLAB's light at
(100, 0, 500) km with Gouraud shading is approximated by shading the colours
from the same direction, so the relief looks similar but not identical.
matplotlib is slower than MATLAB in 3-D; pass stride=2 (or more) to draw
every 2nd cell while exploring.
"""

from __future__ import annotations

import math
import os

import numpy as np
from scipy.special import erf

from .compat import linspace, interp1
from .inputs import Struct, load_spm, loadmat, savemat
from .outputs import load_output, load_particles, load_tseries, resolve_fnr

__all__ = ["show", "movieframe", "hypsometry", "makecmap", "interpcol",
           "makenodelist", "load_cmap", "cmap_rgb", "jet"]

_HERE = os.path.dirname(os.path.abspath(__file__))


def _plt():
    import matplotlib.pyplot as plt
    return plt


# ---------------------------------------------------------------------------
# colour maps
# ---------------------------------------------------------------------------
def load_cmap(name="cmap", case_dir="."):
    """The colour map 'map' from <name>.mat, looked for in case_dir first and
    then in this package (as MATLAB looks in the current folder, then on
    the path). show uses 'cmap-himal', movieframe uses 'cmap'."""
    for d in (case_dir, _HERE):
        p = os.path.join(d, name + ".mat")
        if os.path.exists(p):
            return np.asarray(loadmat(p)["map"], float)
    raise FileNotFoundError(f"{name}.mat is not in {case_dir} or {_HERE}")


def cmap_rgb(cdata, cmap):
    """Colours for values on the 0-5 colour axis of the 5-part SPM colour
    map: interp1(linspace(0,5,N), cmap(:,k), cdata) for k = 1..3.
    Returns an array of shape cdata.shape + (3,)."""
    xi = linspace(0, 5, cmap.shape[0])
    c = np.asarray(cdata, float)
    return np.stack([np.interp(c, xi, cmap[:, k]) for k in range(3)], axis=-1)


def _segment_cmap(cmap, lo, hi):
    from matplotlib.colors import ListedColormap
    return ListedColormap(cmap_rgb(np.linspace(lo, hi, 256), cmap))


def jet(m=256):
    """MATLAB's jet(m) colour map (m x 3)."""
    n = math.ceil(m / 4)
    u = np.r_[np.arange(1, n + 1) / n, np.ones(n - 1), np.arange(n, 0, -1) / n]
    g = math.ceil(n / 2) - (1 if m % 4 == 1 else 0) + np.arange(1, u.size + 1)
    r = g + n
    b = g - n
    J = np.zeros((m, 3))
    for col, idx in ((0, r), (1, g), (2, b)):
        ok = (idx >= 1) & (idx <= m)
        J[idx[ok] - 1, col] = u[ok]
    return J


def makecmap(save=True, plot=True):
    """The 5-part colour map (topography, ice, sediment, water, data) that
    show and movieframe use (makecmap.m). Saves it as cmap.mat in this
    package's folder, where movieframe finds it, replacing the shipped
    cmap.mat, whose colours differ from what makecmap makes. Returns map."""
    xc = linspace(0, 1, 256)

    def part(xp, r, g, b):
        return np.c_[interp1(xp, r, xc), interp1(xp, g, xc), interp1(xp, b, xc)]

    mapt = part([0.0, 0.2, 0.4, 0.7, 0.8, 1.0], [0.6, 0.4, 0.3, 0.8, 0.6, 0.6],
                [0.8, 0.5, 0.4, 0.7, 0.5, 0.3], [0.5, 0.3, 0.2, 0.6, 0.5, 0.2])
    xi = linspace(0, 1, 2)
    mapi = part(xi, [.9, .8], [.9, .8], [.99, .9])          # ice
    maps = part(xi, [.9, .5], [.6, .3], [.2, .1])           # sediment
    mapw = part(xi, [0, 0], [0, 0], [.8, .5])               # water
    dmap = jet(256)                                         # data
    mapd = part(linspace(0, 1, 256), dmap[:, 0], dmap[:, 1], dmap[:, 2])
    cmap = np.vstack([mapt, mapi, maps, mapw, mapd])

    if plot:
        from matplotlib.colors import ListedColormap
        from matplotlib.cm import ScalarMappable
        plt = _plt()
        fig = plt.figure()
        fig.colorbar(ScalarMappable(cmap=ListedColormap(cmap)), ax=fig.add_subplot())
    if save:
        path = os.path.join(_HERE, "cmap.mat")
        savemat(path, {"map": cmap})
        print(f"makecmap: saved {path}")
    return cmap


def interpcol(minval, maxval, val):
    """Jet colours (len(val) x 3) for values val, scaled between minval and
    maxval (interpcol.m). Values outside the range get NaN, as interp1."""
    y = np.arange(0, 1.0001, 0.0625)
    ry = y[::-1]
    cmap = np.zeros((64, 3))
    cmap[23:40, 0] = y
    cmap[40:55, 0] = 1
    cmap[55:64, 0] = ry[:9]
    cmap[7:24, 1] = y
    cmap[23:39, 1] = 1
    cmap[39:56, 1] = ry
    cmap[0:8, 2] = y[9:17]
    cmap[8:23, 2] = 1
    cmap[23:40, 2] = ry
    X = linspace(minval, maxval, 64)
    val = np.atleast_1d(np.asarray(val, float)).ravel()
    return np.stack([interp1(X, cmap[:, k], val) for k in range(3)], axis=1)


# ---------------------------------------------------------------------------
# 3-D drawing helpers
# ---------------------------------------------------------------------------
def _mesh(SPM):
    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    dx, dy = float(SPM.mesh.dx), float(SPM.mesh.dy)
    return np.meshgrid(np.arange(1, nx + 1) * dx - dx / 2, np.arange(1, ny + 1) * dy - dy / 2)


def _shade(rgb, z, dx, dy, hx=1.0):
    # approximates light('position',[100,0,500]*1e3) with gouraud lighting
    from matplotlib.colors import LightSource
    ls = LightSource(azdeg=90.0, altdeg=math.degrees(math.atan2(500.0, 100.0)))
    zz = np.where(np.isfinite(z), z, np.nanmin(z) if np.isfinite(z).any() else 0.0)
    return ls.shade_rgb(np.clip(np.nan_to_num(rgb), 0, 1), zz, blend_mode="soft",
                        vert_exag=hx, dx=dx, dy=dy)


def _surf(ax, X, Y, Z, rgb, stride=1, alpha=1.0):
    fc = np.clip(rgb, 0, 1)
    if alpha < 1:
        fc = np.concatenate([fc, np.full(fc.shape[:2] + (1,), alpha)], axis=-1)
    return ax.plot_surface(X, Y, Z, facecolors=fc, rstride=stride, cstride=stride,
                           linewidth=0, antialiased=False, shade=False)


def _set_view(ax, view, X, Y, Z, hx):
    az, el = view
    ax.view_init(elev=el, azim=az - 90)        # MATLAB azimuth is from -y
    zr = float(np.nanmax(Z) - np.nanmin(Z)) or 1.0
    ax.set_box_aspect((float(np.ptp(X)) or 1.0, float(np.ptp(Y)) or 1.0, zr * hx))


def _colorbar(fig, rect, cmap, lo, hi, vmin, vmax, label, ticks=None):
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    cax = fig.add_axes(rect)
    sm = ScalarMappable(norm=Normalize(vmin, vmax if vmax > vmin else vmin + 1),
                        cmap=_segment_cmap(cmap, lo, hi))
    cb = fig.colorbar(sm, cax=cax)
    vt = np.array([0, 0.25, 0.5, 0.75, 1.0]) if ticks is None else ticks
    cb.set_ticks(vmin + vt * (vmax - vmin))
    cb.set_label(label)
    return cb


def _save_jpg(fig, case_dir, fnr, dpi=100):
    d = os.path.join(case_dir, "flic")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"flic{int(fnr):04d}.jpg")
    fig.savefig(path, dpi=dpi, facecolor=fig.get_facecolor(), pil_kwargs={"quality": 90})
    return path


# ---------------------------------------------------------------------------
# show.m
# ---------------------------------------------------------------------------
_SHOW_FLAGS = {"time": ("time", True), "contours": ("contours", True),
               "withice": ("withice", True), "withsedi": ("withsedi", True),
               "particles": ("particles", True), "nocbar": ("cbar", False),
               "noclose": ("close", False), "close": ("close", True),
               "icethick": ("icethick", True), "iceonly": ("iceonly", True),
               "flowlines": ("flowlines", True), "frame": ("frame", True),
               "jpg": ("jpg", True)}
_SHOW_VALUES = {"file": "fnr", "data": "data", "ncon": "ncon", "dlim": "dlim",
                "tlim": "tlim", "view": "view", "hx": "hx"}
_SHOW_DEFAULTS = dict(fnr=0, time=False, data="bed", contours=False, ncon=50,
                      dlim=None, tlim=None, view=(0, 90), hx=1, withice=False,
                      withsedi=False, particles=False, cbar=True, close=True,
                      icethick=False, iceonly=False, flowlines=False, frame=False,
                      jpg=False, minice=10, stride=1)


def _parse_matlab_args(args, flags, values, kw):
    args = list(args)
    while args:
        a = args.pop(0)
        if a in flags:
            k, v = flags[a]
            kw.setdefault(k, v)
        elif a in values:
            if not args:
                raise ValueError(f"option '{a}' needs a value")
            kw.setdefault(values[a], args.pop(0))
        else:
            print(f"unknown option {a} (ignored)")
    return kw


def show(*args, case_dir=".", **kw):
    """Plot an output file as a 3-D surface, or the time series (show.m).

    Options (MATLAB name -> keyword):
      'file', n      fnr=n        output file n (0 = output0, -1 = input, 'latest')
      'time'         time=True    time series from output/tseries.dat
      'data', name   data=name    colour by a field, or any expression of
                                  fields, e.g. 'sliding+deformation'
      'dlim', [a,b]  dlim=(a,b)   colour range for data
      'tlim', [a,b]  tlim=(a,b)   elevation colour (and contour) range
      'withice'      withice=True add the ice to the surface (pale blend; with
                                  icethick, ice is coloured by its thickness)
      'icethick'     icethick=True
      'iceonly'      iceonly=True with data: colour data only on ice (> minice)
                                  and where non-zero; elsewhere elevation
      'withsedi'     withsedi=True darken cells with surface sediment
      'contours', 'ncon', n       elevation contours (n levels, default 50)
      'flowlines'    flowlines=True add the flowlines in flines.mat
      'particles'    particles=True draw the particles of the file
      'view', [az,el], 'hx', h    view angle and vertical exaggeration
      'nocbar'       cbar=False   no elevation colour bar
      'close' / 'noclose'         close all figures first (default) / new figure
      'jpg'          jpg=True     save ./flic/flic<fnr>.jpg
      'frame'        frame=True   the old makeframe settings: view (190, 40),
                                  new figure, no elevation colour bar,
                                  icethick and iceonly; options given as
                                  well override them
    Also: minice=10 (only ice thicker than this is drawn) and stride=1.

    Returns (ice, bed), as show.m; (None, None) for the time series.
    """
    kw = _parse_matlab_args(args, _SHOW_FLAGS, _SHOW_VALUES, dict(kw))
    if kw.get("frame"):
        for k, v in dict(view=(190, 40), close=False, cbar=False, icethick=True,
                         iceonly=True).items():
            kw.setdefault(k, v)
    unknown = set(kw) - set(_SHOW_DEFAULTS)
    if unknown:
        raise TypeError(f"show: unknown option(s) {sorted(unknown)}")
    o = Struct(**{**_SHOW_DEFAULTS, **kw})

    SPM = load_spm(case_dir)
    fnr = resolve_fnr(o.fnr, case_dir)
    plt = _plt()
    if o.close:
        plt.close("all")
    fig = plt.figure(figsize=(40 / 2.54, 25 / 2.54))

    if o.time:
        _tseries_panels(fig, load_tseries(case_dir))
        return None, None

    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    dx, dy = float(SPM.mesh.dx), float(SPM.mesh.dy)
    if fnr == -1:
        z = np.zeros((ny, nx))
        d = Struct(bed=np.asarray(SPM.data.bed, float), ice=np.asarray(SPM.data.ice, float) + z,
                   sediment=np.asarray(SPM.data.sedi, float) + z, ssedi=z.copy())
    else:
        d = load_output(fnr, case_dir, SPM)
    bed, ice, sediment = d.bed, d.ice, d.sediment

    # ice drawn on the map: only ice thicker than minice; thinner ice is
    # drawn as bare ground. The returned ice is not changed.
    icev = ice.copy()
    icev[icev <= o.minice] = 0
    Xc, Yc = _mesh(SPM)

    # colour data: a field name or an expression of fields
    data = np.asarray(eval(o.data, {"np": np, "__builtins__": {}}, vars(d)), float) \
        * np.ones((ny, nx))

    ax = fig.add_axes([0.1, 0.05, 0.7, 1], projection="3d")
    ax.set_axis_off()
    cmap = load_cmap("cmap-himal", case_dir)

    if o.tlim is not None:
        mintopo, maxtopo = o.tlim
    else:
        mintopo = float(np.min(bed + sediment))
        maxtopo = float(np.max(bed + sediment))

    if o.data != "bed":
        if o.dlim is not None:
            mindata, maxdata = o.dlim
        else:
            mindata, maxdata = float(data.min()), float(data.max())
        cdata = 0.95 * (data - mindata) / (maxdata - mindata + 1e-16)
        cdata = np.clip(cdata, 0, 1) + 4
        if o.iceonly:
            # data only on ice and where non-zero; elevation colours elsewhere
            Id = (icev > 0) | (np.abs(data) > 0)
            if Id.any():
                ctopo = 0.99 * (bed + sediment - mintopo) / (maxtopo - mintopo)
                ctopo = np.clip(ctopo, 0, 0.99)
                cdata = np.where(Id, cdata, ctopo)
        zdata = bed + sediment + icev
        rgb = cmap_rgb(cdata, cmap)
    else:
        # ground surface (bed + sediment), the surface the contours use too
        zdata = bed + sediment
        cdata = 0.99 * (zdata - mintopo) / (maxtopo - mintopo)
        cdata = np.clip(cdata, 0, 0.99)
        if o.withice and o.icethick:
            I = icev > 0
            if I.any():
                iv = icev[I]
                cdata[I] = 0.99 * (iv - iv.min()) / (iv.max() - iv.min() + 1e-6) + 1
        rgb = cmap_rgb(cdata, cmap)
        if o.withice and not o.icethick:
            ci = cmap_rgb(1.1, cmap)
            fi = 0.5 * (erf((icev - 20) / 20) + 1)
            fi[icev == 0] = 0                       # no ice tint on bare ground
            rgb = (1 - fi[..., None]) * rgb + fi[..., None] * ci
        if o.withice:
            zdata = zdata + icev
        if o.withsedi:
            mins, ds = 0.05, 0.05
            fs = 0.5 * (erf((d.ssedi - mins) / ds) + 1)
            fs[d.ssedi < 0.01] = 0
            rgb = (1 - fs[..., None]) * rgb

    _surf(ax, Xc, Yc, zdata, _shade(rgb, zdata, dx, dy, o.hx), o.stride)
    _set_view(ax, o.view, Xc, Yc, zdata, o.hx)

    if o.particles and fnr >= 0:
        p = load_particles(fnr, case_dir)
        # zp = bed + (1-bf)*ice. Surface particles (bf < 0.05) red, others
        # grey, raised 1 m so they aren't hidden in the surface.
        Is = p.bf < 0.05
        ax.plot(p.xp[~Is], p.yp[~Is], p.zp[~Is] + 1, ".", color=(.4, .4, .4), markersize=2)
        ax.plot(p.xp[Is], p.yp[Is], p.zp[Is] + 1, ".r", markersize=2)
        print(f"particles: {p.npa} active, {int(Is.sum())} at the ice surface")

    if o.contours:
        if o.tlim is not None:
            vc = linspace(o.tlim[0], o.tlim[1], o.ncon)
        elif o.withice:
            s = bed + sediment + icev
            vc = linspace(s.min(), s.max(), o.ncon)
        else:
            s = bed + sediment
            vc = linspace(s.min(), s.max(), o.ncon)
        zc = bed + sediment + icev + 10 if o.withice else bed + sediment + 1
        ax.contour(Xc, Yc, zc, levels=np.unique(vc), colors="k", linewidths=0.5)

    if o.flowlines:
        from .flowlines import addflowlines
        addflowlines(ax, case_dir)

    if o.cbar and o.data == "bed":
        _colorbar(fig, [0.85, 0.1, 0.02, 0.4], cmap, 0, 1, mintopo, maxtopo, "elevation (m)")
    if o.data != "bed":
        _colorbar(fig, [0.85, 0.55, 0.02, 0.4], cmap, 4, 4.95, mindata, maxdata, o.data)

    # cell-data points: row nny, column nnx (1-based) from input/nodelist.mat,
    # 20 m above the plotted surface
    if getattr(SPM.mesh, "docelldata", 0):
        nl = loadmat(os.path.join(case_dir, "input", "nodelist.mat"))
        r = np.atleast_1d(np.asarray(nl["nny"])).ravel().astype(int) - 1
        c = np.atleast_1d(np.asarray(nl["nnx"])).ravel().astype(int) - 1
        ax.plot(Xc[r, c], Yc[r, c], zdata[r, c] + 20, ".r", markersize=30)

    if o.jpg:
        _save_jpg(fig, case_dir, fnr)
    return ice, bed


def _tseries_panels(fig, td):
    """The 3 x 3 panels of show('time')."""
    t = td[:, 0]

    def c(k):
        return td[:, k - 1]

    def panel(n, title, ylabel, lines, legend=None, log=False):
        ax = fig.add_subplot(3, 3, n)
        for k, style in lines:
            ax.plot(t, c(k), style)
        ax.grid(True)
        ax.set_xlabel("time")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        if log:
            ax.set_yscale("log")
        if legend:
            ax.legend(legend, loc="best")
        return ax

    panel(1, "T forcing", "Sealevel T (C)", [(10, "-r")])
    panel(2, "Number of iterations", "Number (-)", [(4, "-k"), (13, "-r")], ["velocity", "stress"])
    panel(3, "Time step", "dt", [(2, "-k")])
    panel(4, "Mean ice thickness", "H (m)", [(3, "-k")])
    panel(5, "Max. depth-averaged ice flow", "Ice flow (m/a)", [(5, "-k")])
    panel(6, "Mean effective pressure", "N", [(25, "-b")])
    panel(7, "Erosion rates", "erosion (m/a) log scale)",
          [(6, "-k"), (9, "-b"), (19, "-g"), (20, "-y"), (21, "-r"), (28, "-m")],
          ["periglacial", "quarrying", "hillslope", "landslide", "abrasion", "weathering"], log=True)
    panel(8, "Bed elevation", "Elevation (m)", [(16, "-k"), (17, "-b"), (18, "-r")],
          ["mean", "min", "max"])
    panel(9, "Number of particles", "Number (-)", [(29, "-k"), (30, "-b"), (31, "-r")],
          ["total", "active", "inactive"])
    fig.tight_layout()


# ---------------------------------------------------------------------------
# movieframe.m
# ---------------------------------------------------------------------------
_MOVIE_DEFAULTS = dict(
    mintopo=-2000, maxtopo=4000, hx=20, inview=(-120, 16), Dc=2500,
    showsliding=0, showqw=0, showte=0, showice=1, showabrasion=0, showelevation=1,
    showslidinglines=0, timeseries=0, tsc=10 * 300 / 265, flowlines=0,
    minsliding=0, maxsliding=10, minqw=0, maxqw=0.01, minte=0, maxte=200,
    minabrasion=0, maxabrasion=400)


def movieframe(fnrs, *args, case_dir=".", stride=1, save=True, **settings):
    """One 3-D movie frame per output file in fnrs, saved as
    ./flic/flic<fnr>.jpg (movieframe.m). Settings are keyword arguments or
    MATLAB-style name/value pairs, e.g.
        movieframe(range(1, 51), showelevation=0, showsliding=1, maxsliding=40, hx=10)
        movieframe(range(1, 51), 'showelevation', 0, 'showsliding', 1)
    Settings: mintopo, maxtopo (elevation colour range), hx, inview
    ([azimuth, elevation]), Dc (depth of the block sides), showelevation,
    showabrasion, showsliding, showqw, showte (what colours the bed; the
    first one set wins, in that order; sliding, qw or te also colour the
    ice), showice, showslidinglines, timeseries (temperature panel), tsc,
    flowlines, and the colour ranges minsliding, maxsliding, minqw, maxqw,
    minte, maxte, minabrasion, maxabrasion.

    The ice surface is drawn where the ice is thicker than 100 m: MATLAB
    draws it everywhere at bed + ice - 100, where it is hidden below the bed
    for thinner ice, and matplotlib cannot hide it by depth."""
    if len(args) % 2:
        raise ValueError("movieframe: settings must come in name/value pairs.")
    for k in range(0, len(args), 2):
        settings.setdefault(args[k], args[k + 1])
    if "view" in settings:
        settings["inview"] = settings.pop("view")
    bad = set(settings) - set(_MOVIE_DEFAULTS)
    if bad:
        raise ValueError(f"movieframe: unknown setting {sorted(bad)[0]}")
    o = Struct(**{**_MOVIE_DEFAULTS, **settings})

    plt = _plt()
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    SPM = load_spm(case_dir)
    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    L, H = float(SPM.mesh.L), float(SPM.mesh.H)
    dx, dy = float(SPM.mesh.dx), float(SPM.mesh.dy)
    Xc, Yc = _mesh(SPM)
    cmap = load_cmap("cmap", case_dir)
    col1 = np.array([215, 211, 167]) / 256

    # colour bar: part k of the 5-part map is [k, k+1] on the 0-5 axis.
    # Elevation colours are 0.99*(z-min)/(max-min), data 4+0.95*(d-min)/(max-min)
    if o.showsliding:
        cb = ((o.minsliding, o.maxsliding), 4, 0.95, "Sliding speed (m/y)")
    elif o.showqw:
        cb = ((o.minqw, o.maxqw), 4, 0.95, "Water flux (m2/s)")
    elif o.showte:
        cb = ((o.minte, o.maxte), 4, 0.95, "Normalized pressure (m)")
    elif o.showelevation:
        cb = ((o.mintopo, o.maxtopo), 0, 0.99, "Elevation (m a.s.l.)")
    elif o.showabrasion:
        cb = ((o.minabrasion, o.maxabrasion), 4, 0.95, "Erosion (m)")
    else:
        cb = None

    if o.timeseries:
        # sea-level temperature forcing (row 1 time, row 2 T), as spm uses it
        Tm = np.asarray(SPM.mprop.Temp, float).reshape(2, -1) if np.size(SPM.mprop.Temp) else None
        ttime, Temp = Tm[0], Tm[1]
        if ttime.size == 1:
            ttime = np.array([0.0, float(SPM.mesh.maxtime)])
            Temp = Temp[0] * np.ones(2)

    def rescale(v, lo, hi):
        return np.clip(0.95 * (v - lo) / (hi - lo), 0, 1) + 4

    plt.close("all")
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="k")
    ci = cmap_rgb(1.1, cmap)
    for fnr in np.atleast_1d(fnrs):
        fnr = int(fnr)
        d = load_output(fnr, case_dir, SPM)
        bed, ice = d.bed, d.ice
        fig.clf()
        fig.set_facecolor("k")
        ax1 = fig.add_axes([0.01, -0.075, 0.98, 1], projection="3d")
        ax1.set_facecolor("k")
        ax1.set_axis_off()
        ax1.set_proj_type("persp")
        ax1.set_xlim(0, L)
        ax1.set_ylim(0, H)
        ax1.set_zlim(-4000, 6000)
        ax1.view_init(elev=o.inview[1], azim=o.inview[0] - 90)
        ax1.set_box_aspect((L, H, 10000 * o.hx))

        zdata = bed
        if o.showelevation:
            cdata = np.clip(0.99 * (zdata - o.mintopo) / (o.maxtopo - o.mintopo), 0.01, 0.99)
        elif o.showabrasion:
            cdata = rescale(d.abrasion, o.minabrasion, o.maxabrasion)
        elif o.showsliding:
            cdata = rescale(d.sliding, o.minsliding, o.maxsliding)
        elif o.showqw:
            cdata = rescale(d.qw, o.minqw, o.maxqw)
        elif o.showte:
            cdata = rescale(d.te, o.minte, o.maxte)
        else:
            cdata = np.zeros_like(bed)
        rgb = cmap_rgb(cdata, cmap)
        _surf(ax1, Xc, Yc, zdata, _shade(rgb, zdata, dx, dy, o.hx), stride)

        if o.showice:
            fi = (0.5 * (erf((ice - 100) / 20) + 1))[..., None]
            rgbi = (1 - fi) * rgb + fi * ci
            over = None
            if o.showsliding:
                over = (rescale(d.sliding, o.minsliding, o.maxsliding), np.ones_like(ice))
            elif o.showqw:
                over = (rescale(d.qw, o.minqw, o.maxqw), 0.5 * (erf((d.qw - .001) / .001) + 1))
            elif o.showte:
                over = (rescale(d.te, o.minte, o.maxte), 0.5 * (erf((d.te - 10) / 10) + 1))
            if over is not None:
                f2 = over[1][..., None]
                rgbi = (1 - f2) * rgbi + f2 * cmap_rgb(over[0], cmap)
            zi = zdata + ice - 100
            zice = np.where(ice > 100, zi, np.nan)
            _surf(ax1, Xc, Yc, zice, _shade(rgbi, zice, dx, dy, o.hx), stride, alpha=0.8)

            if o.showslidinglines:
                msliding = d.sliding.mean(axis=1)
                mx = int(math.floor(0.9 * nx))
                for i in range(10, ny - 10 + 1, 10):
                    dxs = 5e3 * msliding[i - 1]
                    enx = max(mx - int(np.round(dxs / dx)), 1)
                    lw = 1 + 2 * np.round(dxs / dx) / nx
                    ax1.plot([Xc[i - 1, mx - 1], Xc[i - 1, mx - 1] - dxs], [Yc[i - 1, mx - 1]] * 2,
                             [zi[i - 1, mx - 1], zi[i - 1, enx - 1]], color=(.4, .4, .4), linewidth=lw)

        # block sides
        sidec = (0.85, 0.85, 0.8)
        yp = np.r_[Yc[:, 0], Yc.max(), Yc.min()]
        zp = np.r_[bed[:, 0], -o.Dc, -o.Dc]
        ax1.add_collection3d(Poly3DCollection([list(zip(np.full_like(yp, Xc.min()), yp, zp))],
                                              facecolors=[sidec]))
        xp = np.r_[Xc[0, :], Xc.max(), Xc.min()]
        zp = np.r_[bed[-1, :], -o.Dc, -o.Dc]
        ax1.add_collection3d(Poly3DCollection([list(zip(xp, np.full_like(xp, Yc.max()), zp))],
                                              facecolors=[sidec]))

        if cb is not None:
            from matplotlib.cm import ScalarMappable
            from matplotlib.colors import Normalize
            (lo, hi), seg, fac, label = cb
            cax = fig.add_axes([.7, .675, .25, .03])
            sm = ScalarMappable(norm=Normalize(lo, hi), cmap=_segment_cmap(cmap, seg, seg + fac))
            c = fig.colorbar(sm, cax=cax, orientation="horizontal")
            v = linspace(0, 1, 5)
            c.set_ticks(lo + v * (hi - lo))
            c.ax.tick_params(colors=col1, labelsize=30)
            c.outline.set_edgecolor(col1)
            c.set_label(label, color=col1, fontsize=32)

        if o.timeseries:
            ax2 = fig.add_axes([0.05, 0.675, 0.55, 0.2])
            ax2.set_facecolor("none")
            for s in ax2.spines.values():
                s.set_color(col1)
            ax2.tick_params(colors=col1, labelsize=30)
            ax2.set_xlabel("Time (yr)", color=col1, fontsize=30)
            ax2.set_ylabel("Sea-level T (C)", color=col1, fontsize=30)
            ax2.set_xlim(0, float(SPM.mesh.maxtime) * o.tsc)
            ax2.set_ylim(Temp.min() - 1, Temp.max() + 1)
            ax2.plot(ttime * o.tsc, Temp, color=col1, linewidth=3)
            mtime = float(SPM.mesh.filetime) * fnr
            dp = np.interp(min(max(mtime, ttime[0]), ttime[-1]), ttime, Temp)
            ax2.plot(mtime * o.tsc, dp, "o", markersize=15, markerfacecolor=col1,
                     markeredgecolor=col1)

        if o.flowlines:
            from .flowlines import addflowlines
            addflowlines(ax1, case_dir)

        if save:
            d_ = os.path.join(case_dir, "flic")
            os.makedirs(d_, exist_ok=True)
            fig.savefig(os.path.join(d_, f"flic{fnr:04d}.jpg"), dpi=100,
                        facecolor="k", pil_kwargs={"quality": 90})
    return fig


# ---------------------------------------------------------------------------
# hypsometry.m
# ---------------------------------------------------------------------------
def _histc(x, edges):
    # MATLAB histc: N(k) counts edges(k) <= x < edges(k+1); the last entry
    # counts x == edges(end)
    x = np.asarray(x, float).ravel()
    N = np.zeros(edges.size)
    k = np.searchsorted(edges, x, side="right") - 1
    ok = (k >= 0) & (k < edges.size - 1)
    np.add.at(N, k[ok], 1)
    N[-1] = np.sum(x == edges[-1])
    return N


_PNAMES = ["abrasion", "quarrying", "weathering", "hillslope", "periglacial"]
_PCOLS = [(.85, .33, .1), (.2, .4, .8), (.47, .67, .19), (.6, .3, .6), (.3, .75, .93)]


def hypsometry(*args, case_dir=".", **kw):
    """Initial and current hypsometry, and the mean bedrock erosion rate of
    each process per elevation bin (hypsometry.m).

        hypsometry('file', fnr)   or   hypsometry(fnr=fnr)
    fnr ('latest' for the newest): left, the hypsometry of the initial bed
    (grey line) and of file fnr (blue); right, the mean erosion rate in each
    elevation bin of file fnr for each process in the output files and
    their total, over the last output interval (file fnr-1 to fnr).
    'since0' (since0=True) averages since the start instead; 'print'
    (print_=True) saves hypso<fnr>.tif. Fluvial and landslide erosion are
    not in the output files, so they are not included."""
    kw = _parse_matlab_args(args, {"print": ("print_", True), "since0": ("since0", True)},
                            {"file": "fnr"}, dict(kw))
    fnr = kw.pop("fnr", 0)
    doprint = kw.pop("print_", False)
    since0 = kw.pop("since0", False)
    Nh = kw.pop("Nh", 30)
    if kw:
        raise TypeError(f"hypsometry: unknown option(s) {sorted(kw)}")

    plt = _plt()
    fig = plt.figure(figsize=(32 / 2.54, 20 / 2.54), facecolor="w")
    SPM = load_spm(case_dir)
    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    Nc = nx * ny
    fnr = resolve_fnr(fnr, case_dir)
    bed0 = np.asarray(SPM.data.bed, float)

    filetime = float(SPM.mesh.filetime)
    mp = os.path.join(case_dir, "input", "mesh.input")
    if os.path.exists(mp):
        m = np.loadtxt(mp, ndmin=1)
        if m.size >= 8:
            filetime = m[7]

    def readfile(n):
        d = load_output(n, case_dir, SPM)
        return d.bed, np.stack([getattr(d, p).ravel(order="F") for p in _PNAMES], axis=1)

    if fnr <= 0:
        bed, E = bed0, None
    else:
        bed, E = readfile(fnr)
        f0 = 0 if since0 else fnr - 1
        E0 = readfile(f0)[1] if f0 > 0 else np.zeros_like(E)
        E = (E - E0) / ((fnr - f0) * filetime)        # m/yr

    maxele = float(max(bed.max(), bed0.max()))
    minele = float(min(bed.min(), bed0.min()))
    edges = linspace(minele, maxele, Nh + 1)
    N0 = _histc(bed0, edges) / Nc
    N = _histc(bed, edges) / Nc
    N0[Nh - 1] += N0[Nh]
    N[Nh - 1] += N[Nh]

    ax = fig.add_subplot(1, 2, 1)
    for i in range(Nh):
        ax.fill([0, N[i], N[i], 0], [edges[i], edges[i], edges[i + 1], edges[i + 1]],
                color=(.3, .4, .6), linewidth=0)
    xs = np.r_[0, np.repeat(N0[:Nh], 2), 0]
    ys = np.r_[edges[0], np.ravel(np.c_[edges[:Nh], edges[1:Nh + 1]]), edges[Nh]]
    hl, = ax.plot(xs, ys, "-", color=(.4, .4, .4), linewidth=1.5)
    ax.set_xlim(0, 1.05 * max(N[:Nh].max(), N0[:Nh].max(), 1e-6))
    ax.set_ylim(minele, maxele)
    ax.set_xlabel("Fraction of cells")
    ax.set_ylabel("Elevation (m)")
    if fnr <= 0:
        ax.set_title("Hypsometry, initial bed")
    else:
        ax.set_title(f"Hypsometry, initial and file {fnr}")
        from matplotlib.patches import Patch
        ax.legend([hl, Patch(color=(.3, .4, .6))], ["initial", f"file {fnr}"], loc="best")

    ax = fig.add_subplot(1, 2, 2)
    if E is None:
        ax.text(0.5, 0.5, "No erosion at the initial state", ha="center", transform=ax.transAxes)
        ax.set_ylim(minele, maxele)
    else:
        yc = 0.5 * (edges[:Nh] + edges[1:Nh + 1])
        b = bed.ravel(order="F")
        binn = np.clip(np.floor((b - minele) / (maxele - minele + 1e-12) * Nh) + 1, 1, Nh).astype(int)
        R = np.full((Nh, len(_PNAMES) + 1), np.nan)
        Et = E.sum(axis=1)
        for i in range(1, Nh + 1):
            I = binn == i
            if I.any():
                R[i - 1, :len(_PNAMES)] = E[I].mean(axis=0)
                R[i - 1, -1] = Et[I].mean()
        R = 1e3 * R                                   # mm/yr
        for k, name in enumerate(_PNAMES):
            if np.any(E[:, k] != 0):
                ax.plot(R[:, k], yc, "-", color=_PCOLS[k], linewidth=1.5, label=name)
        ax.plot(R[:, -1], yc, "-k", linewidth=2, label="total")
        ax.legend(loc="best")
        ax.set_ylim(minele, maxele)
        ax.set_xlabel("Mean erosion rate (mm/yr)")
        ax.set_ylabel("Elevation of file (m)")
        ax.set_title(f"Erosion rate, mean since the start to file {fnr}" if since0
                     else f"Erosion rate, files {f0} to {fnr}")

    if doprint:
        fig.savefig(os.path.join(case_dir, f"hypso{fnr:04d}.tif"), dpi=100)
    return fig


# ---------------------------------------------------------------------------
# makenodelist.m
# ---------------------------------------------------------------------------
def makenodelist(case_dir=".", points=None):
    """Click points on a map (e.g. from show(view=(0, 90))) and save the
    grid cells under them to ./input/nodelist.mat, the cells spm writes
    cell data for (makenodelist.m). Finish with Enter. Or pass points as a
    list of (x, y) in metres instead of clicking. Returns (nnx, nny),
    1-based column and row numbers, as MATLAB."""
    SPM = load_spm(case_dir)
    nx, ny = int(SPM.mesh.nx), int(SPM.mesh.ny)
    dx, dy = float(SPM.mesh.dx), float(SPM.mesh.dy)
    if points is None:
        points = _plt().ginput(n=-1, timeout=0)
    pts = np.asarray(points, float).reshape(-1, 2)
    # 1-based cell indices (cell k spans (k-1)*dx to k*dx)
    nnx = np.clip(np.floor(pts[:, 0] / dx) + 1, 1, nx)
    nny = np.clip(np.floor(pts[:, 1] / dy) + 1, 1, ny)
    savemat(os.path.join(case_dir, "input", "nodelist.mat"),
            {"nnx": nnx.reshape(-1, 1), "nny": nny.reshape(-1, 1)})
    return nnx, nny
