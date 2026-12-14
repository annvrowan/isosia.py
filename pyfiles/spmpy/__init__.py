"""
spmpy: Python tools for spm-4.0.0 (surface processes model with iSOSIA).

They replace the MATLAB mfiles of spm-3.5.3: setting up a run (setup,
massbalance, write), reading the output (load_output, load_particles,
load_tseries, status) and plotting it (show, movieframe, hypsometry,
flowlines and the moraine tools). The spm C code is unchanged.

    from spmpy import *
"""

from .compat import *
from .inputs import *
from .outputs import *
from .plots import *
from .flowlines import *
from .tools import check_result, compare_inputs

__version__ = "4.0.0"
