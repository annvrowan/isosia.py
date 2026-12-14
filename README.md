# isosia.py
The isosia glacial landscape evolution model in Python (spm-4.0.0).

The original surface processes model (spm) containing the integrated second-order shallow ice approximation (isosia) was written in C with Matlab codes to create inputs and visualise outputs. This version migrates the Matlab codes into Python to make the model open source. The spm source code remains in C and has been reviewed and debugged using Claude (version Opus 5.5) to improve model performance and fix minor errors and inconsistencies in the code from the latest Matlab version (spm-3.4.8). 

The model is written in C with OpenMP. A Python package, `spmpy` (`pyfiles/`), sets up the inputs and plots the results.

## Citing spm
Please cite the original iSOSIA model description paper and the version of spm you used (see `CITATION.cff`):

Egholm DL, Knudsen MF, Clark CD, Lesemann, JE (2011) Modeling the flow of glaciers in steep terrains: The integrated second-order shallow ice approximation (iSOSIA). JGR: Earth Surface [http://dx.doi.org/10.1029/2010JF001900](http://dx.doi.org/10.1029/2010JF001900)

Other papers that describe parts of spm are listed in the user guide (`docs/listofpubs.md`).

## spm structure
spm is the landscape evolution model and contains modules representing a range of Earth surface processes:
- glacial processes, including ice flow (isosia), erosion, sediment transport, avalanching and subglacial hydrology
- fluvial processes, including erosion and sediment transport
- hillslope processes, including weathering and landslides
- periglacial processes, including frost cracking
- Lagrangian particles to track sediment and cosmogenic nuclide concentrations


<p align="center">
  <img src="https://github.com/user-attachments/assets/4ebfa036-f142-4aee-b1f9-e5f9e59d43ac" alt="spm-3.5.2 conceptual diagram" width="80%">
</p>





## Requirements

- A C compiler with OpenMP: GCC on Linux, or Homebrew GCC on macOS (`brew install gcc`). Apple's `gcc` is clang, which has no OpenMP.
- Python 3.9 or newer. Install the tools once (this also installs NumPy, SciPy, matplotlib and Pillow):

  ```
  pip install -e spm-4.0.0/pyfiles
  ```

  Or put `spm-4.0.0/pyfiles` on `PYTHONPATH`.

## Build

```
cd spm-4.0.0/source
make                 # Linux: builds spm-4.0.0/spm
make CC=gcc-16       # macOS: use your Homebrew gcc version (ls $(brew --prefix)/bin/gcc-*)
```

`sh gmake` does the same as `make CC=gcc-16`. `make intel` builds with the Intel oneAPI compiler (`icx`), and `make debug` builds `spm-debug` for profiling. (The Makefile still says spm-3.5.3: the C side is unchanged.)

## Run the test case

```
cd spm-4.0.0
./spm test_sim
python test_sim/check_result.py
```

This runs 1,000 years of glaciation on a synthetic landscape in about 13 s on one core, and checks the result against the reference run. See `test_sim/README.md`.

`OMP_NUM_THREADS` sets the number of threads. Set it to the number of physical cores (for example `export OMP_NUM_THREADS=4`).

## Your own simulations

Copy `pyfiles/template.py` into an empty folder that has `input/` and `output/` subfolders. Edit it and run it (`python template.py`) to write the inputs. Then run `spm <folder>`. Watch the run with `python -m spmpy status <folder>`, and look at the results in Python, started in the run folder:

```python
from spmpy import *
status()
show('time')
show('file', 'latest', 'data', 'ice', 'withice')
d = load_output('latest')          # d.bed, d.ice, d.sliding ...
```

The user guide, `docs/users_guide.md`, explains every step, process, parameter and output file.

Things to know before your first real run:

- **Relaxation constants.** `SPM.iprop.ifac` (velocity) and `vbfac` (sliding) must be smaller for finer grids and thicker ice. The defaults (`ifac` 0.1, `sfac` 0.3, `vbfac` 0.1) suit 500 m grids with glaciers like the test case. For other grids, start from `ifac ≤ 0.2·(dx/500 m)²` (0.008 at 100 m), and go lower for thick ice. If spm stops with "The velocity solver has diverged", lower `ifac` (and `vbfac`) and run again.



## Contents

| Path | What |
|---|---|
| `source/` | C source (unchanged from spm-3.5.3); build here |
| `pyfiles/spmpy/` | Python package: `setup`, `write`, `massbalance`, `load_output`, `status`, `show`, `movieframe`, `hypsometry`, flowline and moraine tools |
| `pyfiles/template.py` | Template for a new simulation |
| `test_sim/` | Test case with inputs, reference results, `template.py` and `check_result.py` |
| `docs/users_guide.md` | User guide |
| `LICENSE` | MIT licence |
| `CITATION.cff` | How to cite |

## What's new in 4.0.0

- The MATLAB mfiles are replaced by the Python package `spmpy`: every mfile of spm-3.5.3 (`setup`, `template`, `write`, `massbalance`, `SPMload`, `loaddata`, `loadparticles`, `status`, `show` and the tools in `mfiles/plotting/`) has a Python version with the same name and options.
- `write` writes the same input files as `write.m`, byte for byte, and the readers return the same numbers as `loaddata.m` and `loadparticles.m`.
- The C source is unchanged.


## Licence

MIT; see `LICENSE`.
