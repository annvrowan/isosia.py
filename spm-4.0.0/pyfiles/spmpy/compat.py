"""
MATLAB and Octave built-ins that the spm scripts rely on, reproduced in
NumPy so that the input files come out the same, bit for bit.

NumPy's own linspace and sum round differently in the last bit from MATLAB's
and Octave's, and MATLAB and Octave also differ from each other. Those last
bits end up in the input files (for example the 200 temperatures and melt
rates of the mass balance table in mprop.input), so the functions below
follow one of the two. Which one is set with ``set_compat``:

    set_compat("matlab")   # default: as MATLAB (R2023/R2024, Apple silicon)
    set_compat("octave")   # as GNU Octave 8

The files in test_sim/input were written by Octave, so test_sim/template.py
uses "octave" to reproduce them exactly.
"""

from __future__ import annotations

import math

import numpy as np

__all__ = [
    "set_compat", "get_compat", "linspace", "msum", "meshgrid",
    "scattered_interpolant", "interp1", "interp2_linear", "inpolygon",
    "fmt_d", "fmt_e", "fprintf_values", "fwrite", "num2str",
]

_COMPAT = "matlab"


def set_compat(mode):
    """Choose whose arithmetic linspace() and msum() follow: "matlab"
    (default) or "octave"."""
    global _COMPAT
    mode = str(mode).lower()
    if mode not in ("matlab", "octave"):
        raise ValueError("set_compat: give 'matlab' or 'octave'")
    _COMPAT = mode


def get_compat():
    return _COMPAT


def _like(like):
    return _COMPAT if like is None else like


# ---------------------------------------------------------------------------
# linspace
# ---------------------------------------------------------------------------
def _matlab_linspace(d1, d2, n):
    # MATLAB: d1 + (0:n-1).*(d2-d1)./(n-1), with the end points set exactly
    # and a special case for symmetric ranges.
    n1 = n - 1
    k = np.arange(n, dtype=float)
    c = (d2 - d1) * (n1 - 1)
    if math.isinf(c):
        if math.isinf(d2 - d1):
            y = d1 + (d2 / n1) * k - (d1 / n1) * k
        else:
            y = d1 + k * ((d2 - d1) / n1)
    elif d1 == -d2:
        y = np.arange(-n1, n1 + 1, 2, dtype=float) * (d2 / n1)
    else:
        y = d1 + (k * (d2 - d1)) / n1
    if d1 == d2:
        y[:] = d1
    else:
        y[0] = d1
        y[-1] = d2
    return y


def _octave_linspace(d1, d2, n):
    # Octave 8: built from both ends towards the middle with one step size.
    y = np.empty(n)
    y[0] = d1
    y[-1] = d2
    delta = (d2 - d1) / (n - 1)
    if math.isinf(delta):
        delta = math.nan
    n2 = n // 2
    i = np.arange(1, n2, dtype=float)
    y[1:n2] = d1 + i * delta
    y[n - 2:n - 1 - n2:-1] = d2 - i * delta
    if n % 2 == 1:
        y[n2] = 0.0 if d1 == -d2 else (d1 + d2) / 2
    return y


def linspace(d1, d2, n=100, like=None):
    """MATLAB/Octave ``linspace(d1, d2, n)`` (a 1-D array)."""
    d1 = float(d1)
    d2 = float(d2)
    n = int(math.floor(n))
    if n < 1:
        return np.zeros(0)
    if n == 1:
        return np.array([d2])
    if _like(like) == "octave":
        return _octave_linspace(d1, d2, n)
    return _matlab_linspace(d1, d2, n)


def meshgrid(x, y):
    """``[X, Y] = meshgrid(x, y)``: arrays of shape (len(y), len(x))."""
    return np.meshgrid(np.asarray(x, float), np.asarray(y, float))


# ---------------------------------------------------------------------------
# sum
# ---------------------------------------------------------------------------
def msum(v, like=None):
    """``sum(v)`` of a vector, added in the order MATLAB or Octave adds it.

    Octave adds the elements one after another. MATLAB (R2023/24 on Apple
    silicon) keeps four interleaved partial sums and adds them at the end.
    (Python's built-in sum() uses compensated summation since Python 3.12,
    and numpy.sum adds pairwise, so neither matches.)"""
    x = np.asarray(v, float).ravel(order="F").tolist()
    if _like(like) == "octave":
        s = 0.0
        for e in x:
            s += e
        return s
    acc = [0.0, 0.0, 0.0, 0.0]
    for k, e in enumerate(x):
        acc[k & 3] += e
    return ((acc[0] + acc[1]) + acc[2]) + acc[3]


# ---------------------------------------------------------------------------
# scatteredInterpolant / griddata (linear)
# ---------------------------------------------------------------------------
class scattered_interpolant:
    """Linear interpolation of scattered points, as MATLAB's
    ``F = scatteredInterpolant(x, y, z); F(X, Y)`` or Octave's
    ``griddata(x, y, z, X, Y)``.

    The points are triangulated with Qhull using Octave's options
    ("Qt Qbb Qc"), which gives the same triangles as Octave's delaunay, and
    each query point gets the value of the plane through its triangle,
    computed with the same arithmetic as Octave's griddata. Because Qhull's
    vertex order inside a triangle is not available from SciPy, the result
    can differ from Octave's (and MATLAB's) in the last bits: on test_sim,
    by at most 6e-12 m. MATLAB and Octave themselves differ by 4e-12 m there.

    extrapolation: "linear" (default, as scatteredInterpolant: points
    outside the convex hull take the plane of the nearest boundary
    triangle), "nearest" (value of the nearest data point) or "none" (NaN,
    as griddata).
    """

    def __init__(self, x, y, z, extrapolation="linear"):
        from scipy.spatial import Delaunay
        self.x = np.asarray(x, float).ravel(order="F")
        self.y = np.asarray(y, float).ravel(order="F")
        self.z = np.asarray(z, float).ravel(order="F")
        if not (self.x.size == self.y.size == self.z.size):
            raise ValueError("scattered_interpolant: x, y and z must have the same length")
        self.tri = Delaunay(np.c_[self.x, self.y], qhull_options="Qt Qbb Qc")
        self.extrapolation = extrapolation

    def _plane(self, simp, xi, yi):
        x, y, z = self.x, self.y, self.z
        t = self.tri.simplices[simp]
        x1, x2, x3 = x[t[:, 0]], x[t[:, 1]], x[t[:, 2]]
        y1, y2, y3 = y[t[:, 0]], y[t[:, 1]], y[t[:, 2]]
        z1, z2, z3 = z[t[:, 0]], z[t[:, 1]], z[t[:, 2]]
        a0, a1, a2 = x2 - x1, y2 - y1, z2 - z1
        b0, b1, b2 = x3 - x1, y3 - y1, z3 - z1
        N = np.stack([a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0], axis=1)
        n = _octave_rownorm(N)
        N = N / n[:, None]
        D = -(N[:, 0] * x1 + N[:, 1] * y1 + N[:, 2] * z1)
        return -(N[:, 0] * xi + N[:, 1] * yi + D) / N[:, 2]

    def __call__(self, X, Y):
        X = np.asarray(X, float)
        Y = np.asarray(Y, float)
        X, Y = np.broadcast_arrays(X, Y)
        xi = X.ravel(order="F")
        yi = Y.ravel(order="F")
        out = np.full(xi.size, np.nan)
        simp = self.tri.find_simplex(np.c_[xi, yi])
        ok = simp >= 0
        if ok.any():
            out[ok] = self._plane(simp[ok], xi[ok], yi[ok])
        bad = ~ok & np.isfinite(xi) & np.isfinite(yi)
        if bad.any() and self.extrapolation != "none":
            if self.extrapolation == "nearest":
                from scipy.spatial import cKDTree
                _, k = cKDTree(np.c_[self.x, self.y]).query(np.c_[xi[bad], yi[bad]])
                out[bad] = self.z[k]
            else:
                out[bad] = self._plane(self._boundary_simplex(xi[bad], yi[bad]),
                                       xi[bad], yi[bad])
        return out.reshape(X.shape, order="F")

    def _boundary_simplex(self, px, py):
        # the triangle whose hull edge is nearest to each point
        tri = self.tri
        edges = []
        owner = []
        for s, nb in enumerate(tri.neighbors):
            for k in range(3):
                if nb[k] == -1:
                    v = [tri.simplices[s][j] for j in range(3) if j != k]
                    edges.append(v)
                    owner.append(s)
        e = np.asarray(edges)
        owner = np.asarray(owner)
        ax, ay = self.x[e[:, 0]], self.y[e[:, 0]]
        bx, by = self.x[e[:, 1]], self.y[e[:, 1]]
        dx, dy = bx - ax, by - ay
        L2 = dx * dx + dy * dy
        res = np.empty(px.size, int)
        for i in range(px.size):
            t = np.clip(((px[i] - ax) * dx + (py[i] - ay) * dy) / L2, 0, 1)
            d2 = (ax + t * dx - px[i]) ** 2 + (ay + t * dy - py[i]) ** 2
            res[i] = owner[int(np.argmin(d2))]
        return res


def _octave_rownorm(N):
    # Octave's norm(N, "rows"): 2-norm of each row with a scaled accumulator
    out = np.empty(N.shape[0])
    for r in range(N.shape[0]):
        scl = 0.0
        s = 1.0
        for v in N[r].tolist():
            t = abs(v)
            if t == 0:
                continue
            if scl == t:
                s += 1.0
            elif scl < t:
                s *= (scl / t) ** 2
                s += 1.0
                scl = t
            else:
                s += (t / scl) ** 2
        out[r] = scl * math.sqrt(s)
    return out


# ---------------------------------------------------------------------------
# interp1 / interp2 / inpolygon
# ---------------------------------------------------------------------------
def interp1(x, v, xq, extrap=np.nan):
    """``interp1(x, v, xq)`` (linear). Points outside [min(x), max(x)] get
    ``extrap`` (NaN, as MATLAB), unless extrap="clip"."""
    x = np.asarray(x, float).ravel()
    v = np.asarray(v, float).ravel()
    order = np.argsort(x, kind="stable")
    x, v = x[order], v[order]
    xq = np.asarray(xq, float)
    r = np.interp(xq, x, v)
    if not (isinstance(extrap, str) and extrap == "clip"):
        r = np.where((xq < x[0]) | (xq > x[-1]), extrap, r)
    return r


def _lerp(a, b, t, s):
    return np.where(a == b, a, a * s + b * t)


def interp2_linear(xg, yg, Z, xq, yq, extrapval=np.nan):
    """``interp2(Xg, Yg, Z, Xq, Yq, 'linear', extrapval)`` for a meshgrid-style
    grid (same arithmetic as MATLAB's griddedInterpolant)."""
    xg = np.asarray(xg, float)
    yg = np.asarray(yg, float)
    if xg.ndim == 2:
        xg = xg[0, :]
    if yg.ndim == 2:
        yg = yg[:, 0]
    Z = np.asarray(Z, float)
    xq, yq = np.broadcast_arrays(np.asarray(xq, float), np.asarray(yq, float))
    if xg[0] > xg[-1]:
        xg = xg[::-1]
        Z = Z[:, ::-1]
    if yg[0] > yg[-1]:
        yg = yg[::-1]
        Z = Z[::-1, :]
    ix = np.clip(np.searchsorted(xg, xq, side="right") - 1, 0, xg.size - 2)
    iy = np.clip(np.searchsorted(yg, yq, side="right") - 1, 0, yg.size - 2)
    tx = (xq - xg[ix]) / (xg[ix + 1] - xg[ix])
    ty = (yq - yg[iy]) / (yg[iy + 1] - yg[iy])
    sx = 1.0 - tx
    sy = 1.0 - ty
    v = _lerp(_lerp(Z[iy, ix], Z[iy, ix + 1], tx, sx),
              _lerp(Z[iy + 1, ix], Z[iy + 1, ix + 1], tx, sx), ty, sy)
    out = (xq < xg[0]) | (xq > xg[-1]) | (yq < yg[0]) | (yq > yg[-1]) \
        | np.isnan(xq) | np.isnan(yq)
    return np.where(out, extrapval, v)


def inpolygon(xq, yq, xv, yv):
    """MATLAB ``inpolygon``: True for points inside or on the edge of the
    polygon (xv, yv), which is closed automatically."""
    xq = np.asarray(xq, float)
    yq = np.asarray(yq, float)
    xv = np.asarray(xv, float).ravel()
    yv = np.asarray(yv, float).ravel()
    if xv[0] != xv[-1] or yv[0] != yv[-1]:
        xv = np.append(xv, xv[0])
        yv = np.append(yv, yv[0])
    shape = np.broadcast(xq, yq).shape
    px = np.broadcast_to(xq, shape).ravel()
    py = np.broadcast_to(yq, shape).ravel()
    inside = np.zeros(px.size, bool)
    on = np.zeros(px.size, bool)
    scale = max(np.ptp(xv), np.ptp(yv), 1.0)
    tol = 10 * np.finfo(float).eps * scale * scale
    for k in range(xv.size - 1):
        x1, y1, x2, y2 = xv[k], yv[k], xv[k + 1], yv[k + 1]
        cond = (y1 > py) != (y2 > py)
        if np.any(cond):
            xint = x1 + (py[cond] - y1) * (x2 - x1) / (y2 - y1)
            inside[cond] ^= px[cond] < xint
        cross = (x2 - x1) * (py - y1) - (y2 - y1) * (px - x1)
        within = (px >= min(x1, x2)) & (px <= max(x1, x2)) & \
                 (py >= min(y1, y2)) & (py <= max(y1, y2))
        on |= within & (np.abs(cross) <= tol)
    return (inside | on).reshape(shape)


# ---------------------------------------------------------------------------
# fprintf / fwrite / num2str
# ---------------------------------------------------------------------------
def fmt_d(v, like=None):
    """fprintf('%d') and ('%ld'): whole numbers as integers. Anything else
    falls back to '%e' in MATLAB and to '%g' in Octave."""
    v = float(v)
    if math.isnan(v):
        return "NaN"
    if math.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    octave = _like(like) == "octave"
    if v == math.floor(v) and not (octave and abs(v) >= 2.0 ** 63):
        return "%d" % int(v)
    return ("%g" if octave else "%e") % v


def fmt_e(v):
    """fprintf('%5.7e')."""
    v = float(v)
    if math.isnan(v):
        return "  NaN"
    if math.isinf(v):
        return "  Inf" if v > 0 else " -Inf"
    return "%5.7e" % v


def fprintf_values(fid, kind, value):
    """fprintf(fid, '%d\\n' or '%5.7e\\n', value): the format is repeated
    for every element, in column-major order."""
    for v in np.asarray(value, dtype=float).ravel(order="F"):
        fid.write((fmt_d(v) if kind == "d" else fmt_e(v)) + "\n")


def fwrite(fid, value, precision):
    """fwrite(fid, A, 'double'|'int'): column-major, little-endian. 'int'
    rounds to the nearest integer (halves away from zero) and saturates."""
    a = np.asarray(value)
    if a.dtype == bool:
        a = a.astype(np.int32)
    a = np.asarray(a, dtype=float)
    if precision == "double":
        fid.write(a.astype("<f8").tobytes(order="F"))
    elif precision in ("int", "int32"):
        r = np.where(np.isnan(a), 0.0, a)
        r = np.trunc(r + np.copysign(0.5, r))
        r = np.clip(r, np.iinfo(np.int32).min, np.iinfo(np.int32).max)
        fid.write(r.astype("<i4").tobytes(order="F"))
    else:
        raise ValueError(precision)


def num2str(v, fmt=None):
    """MATLAB num2str for a scalar (or with a format such as '%.4g')."""
    v = float(v)
    if fmt is not None:
        return fmt % v
    if math.isnan(v):
        return "NaN"
    if math.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    if v == math.floor(v) and abs(v) < 1e15:
        return "%d" % int(v)
    p = max(int(math.floor(math.log10(abs(v)))) + 5, 5) if v != 0 else 5
    return "%.*g" % (min(p, 16), v)
