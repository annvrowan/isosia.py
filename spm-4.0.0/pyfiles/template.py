"""
template.py for spm-4.0.0

Template for setting up a model run: copy it to the run folder, edit the
settings, and run it to write the input files:

    python template.py           # writes ./input next to this file
    python template.py --plot    # also shows the bed and the forcing

The run folder needs:
    input/      (written by this template)
    output/     (spm writes the results here)
    template.py (this file)
    the DEM of the model domain. This example loads synthetic_fluvial.mat,
    which is in spm-4.0.0/test_sim; copy it to the run folder.

spmpy must be importable: install it once with
    pip install -e /path/to/spm-4.0.0/pyfiles
or set PYTHONPATH=/path/to/spm-4.0.0/pyfiles.

Switches for processes: 1 = on, 0 = off. Python counts from 0, so MATLAB's
SPM.data.fixflag(:,1) = 1 is SPM.data.fixflag[:, 0] = 1 here.
"""

import os
import sys

import numpy as np

from spmpy import setup, massbalance, write, loadmat, linspace, meshgrid, scattered_interpolant

case_dir = os.path.dirname(os.path.abspath(__file__))

# ****** mesh data ******
L = 40e3; H = 20e3                       # dimensions of domain (m)
nx = 80; ny = 40                         # number of cells in each axis, sets the grid spacing
SPM = setup(L, H, nx, ny)                # default settings for this domain

# ***** temperature forcing time series *******
t = 0; T = 7
SPM.mprop.Temp = np.vstack([t, T])       # t-T data: row 1 time (yr), row 2 sea-level T (C)

# ****** bed topography ******
x = linspace(0, SPM.mesh.L, SPM.mesh.nx)
y = linspace(0, SPM.mesh.H, SPM.mesh.ny)
X, Y = meshgrid(x, y)

topo = loadmat(os.path.join(case_dir, "synthetic_fluvial.mat"))
F = scattered_interpolant(topo["xt"], topo["yt"], topo["zt"])
bed = F(X, Y)
SPM.data.bed = bed

if "--plot" in sys.argv:
    import matplotlib.pyplot as plt
    fig = plt.figure(1)
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    ax.plot_surface(X, Y, bed, cmap="terrain")
    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(np.atleast_1d(t), np.atleast_1d(T), "o-")

# ****** mass balance (positive degree day) ******
SPM = massbalance(SPM, 0, 1)

# ****** write input files for spm ******
write(SPM, case_dir)

if "--plot" in sys.argv:
    plt.show()
