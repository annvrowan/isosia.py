"""
template.py (test_sim) for spm-4.0.0

Test simulation: a synthetic river landscape (synthetic_fluvial.mat) on a
40 x 20 km grid with 500 m cells, glaciated for 1,000 years with sliding and
glacial erosion.

    python template.py          # writes ./input next to this file

The ./input in this folder was written by this setup (in Octave, from
template.m in spm-3.5.3), so you can also run spm directly without Python.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import spmpy
except ImportError:                      # not installed: use ../pyfiles
    sys.path.insert(0, os.path.join(HERE, "..", "pyfiles"))
    import spmpy
from spmpy import setup, massbalance, write, loadmat, linspace, meshgrid, scattered_interpolant

# The files in ./input were written by Octave. Octave's linspace and sum
# round differently from MATLAB's in the last bit, so follow Octave here to
# get the same files. Leave this line out for your own runs (default: MATLAB).
spmpy.set_compat("octave")

case_dir = HERE

# ****** mesh data ******
L = 40e3; H = 20e3                       # domain size in x and y (m)
nx = 80; ny = 40                         # number of cells in x and y (500 m cells)
SPM = setup(L, H, nx, ny)                # default settings

SPM.mesh.doice = 1                       # glaciers
SPM.mesh.dosliding = 1                   # basal sliding
SPM.mesh.doglacialerosion = 1            # quarrying and abrasion
SPM.mesh.maxtime = 1000                  # run length (yr)
SPM.mesh.filetime = 100                  # years between output files

# ***** temperature forcing time series *******
t = 0; T = 7
SPM.mprop.Temp = np.vstack([t, T])       # constant sea-level temperature (C)

# ****** bed topography ******
x = linspace(0, SPM.mesh.L, SPM.mesh.nx)
y = linspace(0, SPM.mesh.H, SPM.mesh.ny)
X, Y = meshgrid(x, y)

topo = loadmat(os.path.join(HERE, "synthetic_fluvial.mat"))
F = scattered_interpolant(topo["xt"], topo["yt"], topo["zt"])
SPM.data.bed = F(X, Y)

# ****** mass balance (positive degree day) ******
SPM = massbalance(SPM, 0, 1)

# ****** write input files for spm ******
write(SPM, case_dir)
