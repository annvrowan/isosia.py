"""
Setting up a model run: the Python versions of setup.m, write.m,
massbalance.m and SPMload.m from spm-3.5.3.

    SPM = setup(L, H, nx, ny)          # default settings (setup.m)
    SPM.mesh.doice = 1                  # change what you need
    SPM.data.bed = ...
    SPM = massbalance(SPM, 0, 1)        # degree-day mass balance table
    write(SPM)                          # ./input/*.input and ./input/SPM.mat

SPM is a nested Struct, so the code reads like the MATLAB: SPM.mesh.nx,
SPM.data.bed. Grids are NumPy arrays of shape (ny, nx), oriented as in
MATLAB (row = y, column = x). write() stores them column-major, as MATLAB's
fwrite does and as spm expects.

Every function that reads or writes files takes ``case_dir`` (default "."),
the run folder that holds input/ and output/: the folder you would cd to in
MATLAB.
"""

from __future__ import annotations

import copy
import os
from types import SimpleNamespace

import numpy as np
import scipy.io as sio

from .compat import fprintf_values, fwrite, linspace, msum, interp1

__all__ = ["Struct", "loadmat", "savemat", "load_spm", "SPMload", "setup",
           "write", "massbalance"]


# ---------------------------------------------------------------------------
# Struct and .mat files
# ---------------------------------------------------------------------------
class Struct(SimpleNamespace):
    """Attribute container standing in for a MATLAB struct. Fields keep the
    order they were set in, as in MATLAB. SPM.mesh and SPM['mesh'] both work."""

    def __getitem__(self, key):
        return getattr(self, key)

    def __setitem__(self, key, value):
        setattr(self, key, value)

    def __contains__(self, key):
        return hasattr(self, key)

    def keys(self):
        return list(vars(self).keys())

    def copy(self):
        return copy.deepcopy(self)

    def to_dict(self, matlab=False):
        """Nested dict. matlab=True stores every number as a double, as
        MATLAB does, so MATLAB doesn't do integer arithmetic with them."""
        out = {}
        for k, v in vars(self).items():
            if isinstance(v, Struct):
                out[k] = v.to_dict(matlab)
            elif matlab and isinstance(v, (bool, int, float, np.number)):
                out[k] = float(v)
            elif matlab and isinstance(v, np.ndarray) and v.dtype.kind in "biuf":
                out[k] = v.astype(float)
            elif matlab and isinstance(v, (list, tuple)) and v and \
                    all(isinstance(e, (int, float, np.number)) for e in v):
                out[k] = np.asarray(v, float)
            else:
                out[k] = v
        return out


def _from_mat(v):
    if isinstance(v, np.ndarray) and v.dtype == object and v.size == 1:
        return _from_mat(v.flat[0])
    if isinstance(v, sio.matlab.mat_struct):
        return Struct(**{k: _from_mat(getattr(v, k)) for k in v._fieldnames})
    if isinstance(v, np.ndarray) and v.dtype.kind == "U":
        return str(v.item()) if v.size == 1 else "".join(v.ravel().tolist())
    if isinstance(v, np.ndarray) and v.size == 1 and v.dtype != object:
        return v.flat[0].item()
    if isinstance(v, np.ndarray) and v.dtype.kind in "iu":
        return v.astype(float)
    return v


def loadmat(path):
    """Load a .mat file into a dict of Structs, arrays and scalars. Arrays
    keep MATLAB's 2-D shapes (a 90x1 vector stays 90x1)."""
    raw = sio.loadmat(path, squeeze_me=False, struct_as_record=False)
    return {k: _from_mat(v) for k, v in raw.items() if not k.startswith("__")}


def savemat(path, variables):
    """Save a dict of variables (Structs, arrays, numbers) to a .mat file
    that MATLAB and Octave can load. Numbers are stored as doubles."""
    out = {}
    for k, v in variables.items():
        if isinstance(v, Struct):
            out[k] = v.to_dict(matlab=True)
        elif isinstance(v, (bool, int, float, np.number)):
            out[k] = float(v)
        elif isinstance(v, np.ndarray) and v.dtype.kind in "biuf":
            out[k] = v.astype(float)
        else:
            out[k] = v
    sio.savemat(path, out, oned_as="column", do_compression=True)


def load_spm(case_dir="."):
    """SPMload.m: the SPM structure from <case_dir>/input/SPM.mat."""
    return loadmat(os.path.join(case_dir, "input", "SPM.mat"))["SPM"]


SPMload = load_spm


# ---------------------------------------------------------------------------
# setup.m
# ---------------------------------------------------------------------------
def setup(L, H, nx, ny):
    """The default SPM structure for a model L x H (m) with nx x ny cells
    (setup.m). spm uses SI units. Switches: 1 = on, 0 = off."""
    S = Struct()

    # ****** mesh data ******
    m = S.mesh = Struct()
    m.L = L                     # mesh width
    m.H = H                     # mesh height
    m.nx = nx                   # number of cells
    m.ny = ny                   # number of cells
    m.ct = 0.1                  # time step scaling factor
    m.maxtime = 1e4             # length of simulation
    m.filetime = 200            # time between outputs
    m.maxdt = 10.0              # maximum time step (years)
    m.nmoni = 100               # time steps between rows of output/tseries.dat
    m.gravity = 9.81            # acceleration due to gravity
    m.coldbased = 0             # cold-based ice
    m.dofluvial = 0             # fluvial
    m.doice = 0                 # glacial
    m.dosliding = 0             # sliding
    m.slidingmode = 2           # 0:Weertman, 1:Budd, 2:Schoof, 3:Cavity model, 4:Cavity model with hydrology
    m.doperiglacial = 0         # periglacial
    m.doglacialhydrology = 0    # glacial hydrology
    m.doglacialerosion = 0      # glacial erosion
    m.dohillslope = 0           # hillslope processes
    m.dohillslopeerosion = 0    # bedrock erosion on hillslopes
    m.doweathering = 0          # sediment production on hillslopes
    m.dolandslide = 0           # landslide
    m.doavalanche = 0           # avalanche
    m.doisostasy = 0            # isostasy
    m.doorographic = 0          # orographic precipitation
    m.docelldata = 0            # write time series from selected cells
    m.dosediment = 0            # include layer of sediment
    m.doparticles = 0           # use Lagrangian particles to advect sediment
    m.dodeposit = 0             # allows particles to form sediment when killed
    m.dodebrisablation = 0      # reduce surface ablation due to debris cover
    m.maxb = 10                 # maximum bed gradient
    m.maxs = 10                 # maximum ice surface gradient

    # compute some extra parameters
    m.dx = m.L / m.nx
    m.dy = m.H / m.ny
    m.hmin = min(m.dx, m.dy)

    # ****** iprop data ******
    i = S.iprop = Struct()
    i.gamma = 1.0e-16 * (910.0 * 9.81) ** 3.0   # Flow constant
    i.gamma0 = 1.0e-2           # Viscosity regelation
    i.latentheat = 334000       # Latent heat
    i.Cs = 1                    # sliding parameter (Weertman = 0.1; Budd = 3; Schoof = not needed; Cavity = 1e-3)
    i.ki = 2.14                 # Heat conductivity of ice
    i.rho = 910                 # Density of ice
    i.cp = 2000                 # Heat capacity of ice
    i.ifac = 0.1                # Relaxation constant (velocity). Safe for 500 m grids. ifac <= 0.2*(dx/500 m)^2 (100 m: 0.005 tested safe); 0.5 blows up
    i.sfac = 0.3                # Relaxation constant (stress). 0.3 is safe at 500 m and 100 m; 0.5 stalls at 100 m
    i.vbfac = 0.1               # Relaxation constant (sliding). Safe for 500 m grids. vbfac <= 0.1*(dx/500 m)^2 (100 m: 0.004 tested safe; 0.1 blows up at 100 m)
    i.maxitt_v = 500            # Max iteration (velocity)
    i.maxitt_s = 100            # Max iteration (stress)
    i.C = 0.42                  # Schoof sliding parameter
    i.L0 = 4.0e-4               # Schoof sliding parameter
    i.minbeta = 0.02            # Schoof sliding parameter
    i.mf = 2.0                  # bedrock fracture density for quarrying (read by spm, not used yet)
    i.Kq = 1.0                  # pre-multiplication factor for quarrying
    i.Ka = 1e-3                 # bedrock abrasion rate
    i.ap = 2.0                  # abrasion sliding power
    i.minefac = 1.0e-6          # min abrasion constant
    i.maxerate = 0.1            # max glacial erosion rate (m/yr), applied separately to abrasion and to quarrying

    # ***** mprop data *******
    p = S.mprop = Struct()
    p.mtype = 2                 # mass balance function: 1 = elevation dependent, 2 = temperature dependent, 3 = gridded
    p.avaslope = 0.25           # max stable slope for avalanches
    p.avacurv = -0.1            # min stable curvature for avalanches (wind)
    p.maxacc = 10.0             # maximum accumulation rate
    p.dhice = 1.0               # ice contribution to elevation used to compute mass balance
    p.lrate = 0.006             # lapse rate for air temperature with elevation
    p.mPDD = 1e-3               # Positive degree day factor (see massbalance)
    p.dTa = 8.0                 # Amplitude of seasonal air temperature (see massbalance)
    p.qb = 0.045                # crustal heat flux
    p.Ldebris = 0.4             # ablation reduction beneath debris cover factor (h0; see Rowan et al. 2021, JGR-ES)
    p.Temp = np.array([[0.0], [10.0]])                    # [t;T] data - temperature at sea level
    p.Mrate_h = np.array([[1000.0, 4000.0], [-1.0, 1.0]])  # [h;Mrate] data - use with mtype=1
    p.Mrate_T = np.array([[-10.0, 10.0], [1.0, 1.0], [1.0, 1.0]])  # [T;acc;melt] data - use with mtype=2
    p.dL = 10e3                 # smoothing length scale for orographic precip
    p.precip = 1.0              # precipitation rate
    p.cp = 2.0e-3               # precipitation constant
    p.ch = 1.0e-6               # orographic constant

    # ****** hwprop data ******
    w = S.hwprop = Struct()
    w.a2w = 1                   # fraction of ablation to glacial water
    w.kh = 0.1506
    w.h0 = 0.1
    w.ds = 0.25
    w.ss0 = 0.3
    w.kmin = 1e-7               # min transmissivity for cavities
    w.alpha = 0.7               # cavity area scaling
    w.Ls = 4                    # Cavity spacing
    w.Lc = 200                  # Channel spacing
    w.S0 = 0.1                  # min cavity length
    w.A0 = 0.1                  # min channel cross section
    w.minqw = 1.0e-4            # minimum water flux

    # **** hillslope properties **
    h = S.hprop = Struct()
    h.Ks = 0.01                 # hillslope diffusivity
    h.sc = 0.7                  # critical slope
    h.Ke = 1e-3                 # Hillslope erosion coefficient
    h.Kw = 1e-4                 # Hillslope weathering coefficient w=Kw*exp(-Hs/Ls)
    h.Ls = 1.0                  # sediment thickness cover factor
    h.gamma = 1                 # hillslope landslide strength
    h.Nc = 20                   # number of random landslide cells
    h.maxsedi = 10              # max sediment thickness on hillslopes

    # **** fluvial properties ***
    f = S.fprop = Struct()
    f.pr = 1.0                  # precipitation rate m/yr
    f.rho_s = 2900              # density of sediment grains
    f.Dg = 0.01                 # average grain size
    f.kw = 10.0                 # channel width scaling factor
    f.tau_c = 0.01              # critical shear stress
    f.Kt = 11.1                 # transport capacity scaling
    f.Ke = 1e-3                 # bedrock erosion rate

    # ***** Flexural isostasy ********
    x = S.flexprop = Struct()
    x.Te = 10.0e3               # Elastic thickness
    x.rho_r = 2800              # Density of eroded bedrock
    x.rho_a = 3250              # Density of asthenosphere
    x.ncall = 10                # Call isostasy every ncall timestep

    # ***** Sediment particles **************
    q = S.parprop = Struct()
    q.npmax = 1e6               # max number of particles
    q.minice = 10.0             # minimum ice thickness for ice transport
    q.minsedi = 0.05            # minimum sediment thickness for particle formation
    q.maxsedi = 0.2             # max sediment per particle
    q.maxp = 200                # max particle number in ordinary cell

    # ****** grid data ******
    sh = (int(ny), int(nx))
    d = S.data = Struct()
    d.bed = np.zeros(sh)
    d.ice = np.zeros(sh)
    d.sedi = np.zeros(sh)
    d.precip = np.ones(sh)
    d.include = np.ones(sh)
    d.mrate = np.zeros(sh)
    d.fixflag = np.zeros(sh)
    d.phi = h.sc * np.ones(sh)
    d.CNprod = 4.0 * np.ones(sh)
    d.atten = 150 * np.ones(sh)
    d.Ka = i.Ka * np.ones(sh)
    d.Kq = i.Kq * np.ones(sh)
    d.Cs = i.Cs * np.ones(sh)

    # ******** periglacial data **********
    # The lookup table (T0v, CiT) is only needed when doperiglacial is
    # switched on, so write() loads it from ./input/periglacial_input.mat then.
    g = S.pgprop = Struct()
    g.rho_b = 2900.0
    g.rho_s = 2000.0
    g.Ke = 1.0e-3
    g.maxsedi = 10.0            # Max sediment for periglacial erosion
    g.maxice = 10.0             # Max ice for periglacial erosion

    return S


# ---------------------------------------------------------------------------
# write.m
# ---------------------------------------------------------------------------
_MESH_E1 = ("L", "H")
_MESH_D1 = ("nx", "ny")
_MESH_E2 = ("hmin", "ct", "maxtime", "filetime", "maxdt", "gravity", "maxb", "maxs")
_MESH_D2 = ("nmoni", "slidingmode", "coldbased", "dofluvial", "doice", "dosliding",
            "doperiglacial", "doglacialhydrology", "doglacialerosion", "dohillslope",
            "dohillslopeerosion", "doweathering", "dolandslide", "doavalanche",
            "doorographic", "doisostasy", "docelldata", "dosediment", "doparticles",
            "dodeposit", "dodebrisablation")


def _as2d(a):
    a = np.asarray(a, float)
    if a.ndim == 0:
        return a.reshape(1, 1)
    if a.ndim == 1:                 # a MATLAB column such as [t;T] with scalars
        return a.reshape(-1, 1)
    return a


def write(SPM, case_dir="."):
    """Write the input files spm reads to <case_dir>/input/ (write.m):
    mesh.input, iprop.input and parprop.input (text), mprop, hwprop, hprop,
    fprop, flexprop and meshdata.input (binary), periglacial.input if
    doperiglacial is on, cellnumbers.input if docelldata is on, and SPM.mat.

    The files are the same, byte for byte, as the ones write.m writes from
    the same SPM structure. As in write.m, data.phi, data.Ka, data.Kq and
    data.Cs are reset from hprop.sc, iprop.Ka, iprop.Kq and iprop.Cs before
    they are written. The SPM you pass in is not changed (MATLAB passes it
    by value); the SPM saved in SPM.mat has the reset grids."""
    SPM = copy.deepcopy(SPM)
    inp = os.path.join(case_dir, "input")
    if not os.path.isdir(inp):
        raise FileNotFoundError(f"write: there is no {inp} folder. Make input/ and output/ "
                                "in the run folder first.")
    m, i, p, w, h, f, x, q, d = (SPM.mesh, SPM.iprop, SPM.mprop, SPM.hwprop, SPM.hprop,
                                 SPM.fprop, SPM.flexprop, SPM.parprop, SPM.data)
    ny, nx = int(m.ny), int(m.nx)

    # File mesh.input
    with open(os.path.join(inp, "mesh.input"), "w", newline="\n") as fid:
        for k in _MESH_E1:
            fprintf_values(fid, "e", getattr(m, k))
        for k in _MESH_D1:
            fprintf_values(fid, "d", getattr(m, k))
        for k in _MESH_E2:
            fprintf_values(fid, "e", getattr(m, k))
        for k in _MESH_D2:
            fprintf_values(fid, "d", getattr(m, k))

    # File iprop.input
    with open(os.path.join(inp, "iprop.input"), "w", newline="\n") as fid:
        for k in ("gamma", "gamma0", "latentheat", "ki", "rho", "cp", "ifac", "sfac", "vbfac"):
            fprintf_values(fid, "e", getattr(i, k))
        for k in ("maxitt_v", "maxitt_s"):
            fprintf_values(fid, "d", getattr(i, k))
        for k in ("C", "L0", "minbeta", "mf", "ap", "minefac", "maxerate"):
            fprintf_values(fid, "e", getattr(i, k))

    # File mprop.input
    with open(os.path.join(inp, "mprop.input"), "wb") as fid:
        fwrite(fid, p.mtype, "int")
        for k in ("avaslope", "avacurv", "maxacc", "dhice", "lrate", "qb", "Ldebris"):
            fwrite(fid, getattr(p, k), "double")
        for k in ("Temp", "Mrate_h", "Mrate_T"):
            a = _as2d(getattr(p, k))
            fwrite(fid, a.shape[1], "int")           # length(X(1,:))
            fwrite(fid, a, "double")
        for k in ("dL", "precip", "cp", "ch"):
            fwrite(fid, getattr(p, k), "double")

    # File hwprop.input
    with open(os.path.join(inp, "hwprop.input"), "wb") as fid:
        for k in ("a2w", "S0", "A0", "kh", "h0", "ds", "ss0", "kmin", "alpha", "Ls",
                  "Lc", "minqw"):
            fwrite(fid, getattr(w, k), "double")

    # File hprop.input
    with open(os.path.join(inp, "hprop.input"), "wb") as fid:
        for k in ("Ks", "sc", "Ke", "Kw", "Ls", "gamma"):
            fwrite(fid, getattr(h, k), "double")
        fwrite(fid, h.Nc, "int")
        fwrite(fid, h.maxsedi, "double")

    # File fprop.input
    with open(os.path.join(inp, "fprop.input"), "wb") as fid:
        for k in ("pr", "rho_s", "Dg", "kw", "tau_c", "Kt", "Ke"):
            fwrite(fid, getattr(f, k), "double")

    # File flexprop.input
    with open(os.path.join(inp, "flexprop.input"), "wb") as fid:
        for k in ("Te", "rho_r", "rho_a"):
            fwrite(fid, getattr(x, k), "double")
        fwrite(fid, x.ncall, "int")

    # File parprop.input
    with open(os.path.join(inp, "parprop.input"), "w", newline="\n") as fid:
        fprintf_values(fid, "d", q.npmax)
        for k in ("minice", "minsedi", "maxsedi"):
            fprintf_values(fid, "e", getattr(q, k))
        fprintf_values(fid, "d", q.maxp)

    # File meshdata.input
    d.phi = h.sc * np.ones((ny, nx))
    d.Ka = i.Ka * np.ones((ny, nx))
    d.Kq = i.Kq * np.ones((ny, nx))
    d.Cs = i.Cs * np.ones((ny, nx))
    with open(os.path.join(inp, "meshdata.input"), "wb") as fid:
        for k, prec in (("bed", "double"), ("ice", "double"), ("sedi", "double"),
                        ("precip", "double"), ("include", "int"), ("mrate", "double"),
                        ("fixflag", "int"), ("phi", "double"), ("CNprod", "double"),
                        ("atten", "double"), ("Ka", "double"), ("Kq", "double"),
                        ("Cs", "double")):
            fwrite(fid, getattr(d, k), prec)

    # File periglacial.input
    if m.doperiglacial:
        g = SPM.pgprop
        if not hasattr(g, "CiT"):
            # spm uses only the temperature-only table CiT(T0v); Hsv, Ci and
            # Tr in the .mat are not used
            path = os.path.join(inp, "periglacial_input.mat")
            if not os.path.exists(path):
                raise FileNotFoundError(f"write: {path} is needed because "
                                        "SPM.mesh.doperiglacial is on")
            pg = loadmat(path)
            g.nT0 = int(np.size(pg["T0v"]))
            g.T0v = pg["T0v"]
            g.CiT = pg["CiT"]
        with open(os.path.join(inp, "periglacial.input"), "wb") as fid:
            fwrite(fid, g.nT0, "int")
            fwrite(fid, g.T0v, "double")
            fwrite(fid, g.CiT, "double")
            for k in ("rho_b", "rho_s", "Ke", "maxsedi", "maxice"):
                fwrite(fid, getattr(g, k), "double")

    # File cellnumbers.input
    if m.docelldata:
        # nodelist.mat holds 1-based MATLAB indices: nnx = column (x),
        # nny = row (y). spm reads each cell as (row, column) with 0-based C
        # indices, so write nny-1 then nnx-1.
        nl = loadmat(os.path.join(inp, "nodelist.mat"))
        nnx = np.atleast_1d(np.asarray(nl["nnx"], float)).ravel(order="F")
        nny = np.atleast_1d(np.asarray(nl["nny"], float)).ravel(order="F")
        ncells = nnx.size
        if ncells > 100:
            raise ValueError(f"write: nodelist.mat has {ncells} cells; spm allows at most 100")
        if np.any((nnx < 1) | (nnx > nx) | (nny < 1) | (nny > ny)):
            raise ValueError(f"write: nodelist.mat has cells outside the {ny} x {nx} grid")
        with open(os.path.join(inp, "cellnumbers.input"), "wb") as fid:
            fwrite(fid, ncells, "int")
            for a, b in zip(nny, nnx):
                fwrite(fid, a - 1, "int")
                fwrite(fid, b - 1, "int")

    # write the SPM structure
    savemat(os.path.join(inp, "SPM.mat"), {"SPM": SPM})


# ---------------------------------------------------------------------------
# massbalance.m
# ---------------------------------------------------------------------------
def massbalance(SPM, fg=0, precipfactor=1.0):
    """The degree-day mass balance table SPM.mprop.Mrate_T (massbalance.m).

    fg = 1 draws accumulation, melt and mass balance against temperature and
    elevation (needs matplotlib). precipfactor scales the accumulation
    (rates are normalised to 1 m/yr precipitation; spm scales them locally
    by SPM.data.precip). Prints the ELA, found by linear interpolation where
    the mass balance first changes sign. Returns SPM; the SPM passed in is
    changed too."""
    mPDD = SPM.mprop.mPDD               # Positive degree day melt rate constant
    dTa = SPM.mprop.dTa                 # Amplitude of seasonal air temperature
    precip = precipfactor
    Tsl = float(_as2d(SPM.mprop.Temp)[1, 0])   # Sea level temperature
    lrate = SPM.mprop.lrate             # lapse rate for air temperature with elevation

    nt = 365                            # days per year
    nd = 200                            # number of temperature points

    T0 = linspace(-2 * dTa, 2 * dTa, nd)            # Temperature range
    time = np.arange(1, nt + 1, dtype=float)        # one year

    # Temp = T0(:)*ones(1,nt) + ones(nd,1)*dTa*sin(2*pi*time(:)'/365)
    Temp = T0[:, None] * np.ones((1, nt)) + \
        (np.ones((nd, 1)) * dTa) * np.sin(2 * np.pi * time / 365)[None, :]

    # positive degree day index and number of days with frost
    PDD = np.zeros(nd)
    nFd = np.zeros(nd)
    for k in range(nd):
        row = Temp[k, Temp[k, :] > 0]
        PDD[k] = msum(row)
        nFd[k] = nt - row.size

    melt = mPDD * PDD                   # melt rate for varying T0
    macc = precip * nFd / nt            # accumulation rate
    mrate = macc - melt                 # mass balance
    h = (Tsl - T0) / lrate              # associated elevation range

    SPM.mprop.Mrate_T = np.vstack([T0, macc, melt])

    # ELA: linear interpolation at the first sign change (printed only)
    ks = np.nonzero(np.diff(np.sign(mrate)) != 0)[0]
    if ks.size == 0:
        ela = np.nan
        print("Warning: massbalance: no ELA in the temperature range")
    else:
        k = ks[0]
        ela = float(interp1(mrate[k:k + 2], h[k:k + 2], 0.0))
    print("ELA = NaN m" if np.isnan(ela) else "ELA = %.0f m" % ela)

    if fg == 1:
        import matplotlib.pyplot as plt
        fig, (a1, a2) = plt.subplots(1, 2)
        a1.plot(T0, -melt, "r", label="Melt")
        a1.plot(T0, macc, "b", label="Accumulation")
        a1.plot(T0, mrate, "k", label="Mass balance")
        a1.legend(loc="lower left")
        a1.grid(True)
        a1.set_xlabel("Temperature (C)")
        a1.set_ylabel("Mass balance (m/y)")
        a2.plot(-melt, h, "r", label="Melt")
        a2.plot(macc, h, "b", label="Accumulation")
        a2.plot(mrate, h, "k", label="Mass balance")
        a2.legend(loc="upper left")
        a2.grid(True)
        a2.set_ylabel("Elevation (m)")
        a2.set_xlabel("Melt rate (m/y)")
    return SPM
