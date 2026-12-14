# spm-4.0.0 user guide

spm (surface processes model) is a landscape evolution model for glaciated and unglaciated mountain landscapes. It includes **iSOSIA** (the integrated second-order shallow ice approximation), a higher-order ice flow model that accounts for longitudinal and transverse stresses, so it works in steep mountain terrain where the simple shallow ice approximation breaks down. Around the ice model, spm couples glacier mass balance, ice temperature, subglacial hydrology, glacial erosion, hillslope, landslide, weathering, periglacial and fluvial processes, flexural isostasy and Lagrangian sediment particles.

This guide is for someone running spm for the first time. It covers building the model, setting up and running a simulation, every input parameter, the output files and the plotting tools. It was checked against the spm-4.0.0 source and Python tools (December 2026).

spm-4.0.0 is spm-3.5.3 with the MATLAB mfiles replaced by a Python package, `spmpy`. The C model is the same code, byte for byte. The input files `spmpy` writes are the same as those the 3.5.3 mfiles write.

**Contents**

1. [How spm is organised](#1-how-spm-is-organised)
2. [What you need](#2-what-you-need)
3. [Building spm](#3-building-spm)
4. [Your first run](#4-your-first-run)
5. [Writing a template](#5-writing-a-template)
6. [Processes and their parameters](#6-processes-and-their-parameters)
7. [Parameter reference](#7-parameter-reference)
8. [Output files](#8-output-files)
9. [Looking at the results](#9-looking-at-the-results)
10. [Running on a server or HPC](#10-running-on-a-server-or-hpc)
11. [Tips and troubleshooting](#11-tips-and-troubleshooting)
12. [Known limitations](#12-known-limitations)
13. [References](#13-references)
14. [Coming from the MATLAB mfiles](#14-coming-from-the-matlab-mfiles)

---

## 1. How spm is organised

spm has two parts:

- **The model** (`spm-4.0.0/source/`) is written in C and parallelised with OpenMP. `spm.c` is the main program; it `#include`s the process modules (`glacial.c`, `thermal.c`, `hydrology.c`, `hillslope.c`, `fluvial.c`, `periglacial.c`, `flexure.c`, `particles.c`) and `inout.c`, so you compile only `spm.c`.
- **The Python package `spmpy`** (`spm-4.0.0/pyfiles/spmpy/`) sets up the inputs and reads and plots the outputs.

A simulation lives in its own folder. A run always follows the same steps:

```
template.py  ──►  setup()  ──►  your changes  ──►  write()  ──►  input/*.input
   (you)         (defaults)    (in template)                          │
                                                                      ▼
            show() / status()  ◄──  output/*.dat  ◄──  spm <simulation folder>
```

1. **`template.py`** (one per simulation, written by you) calls `setup`, changes the parameters it needs, builds the bed topography and climate forcing, and calls `write`.
2. **`setup(L, H, nx, ny)`** returns a structure `SPM` filled with default values for every parameter. Override values in your template; don't edit `setup` itself.
3. **`write(SPM)`** writes the `SPM` structure into the binary and text files in `input/`, and saves the structure as `input/SPM.mat` (the plotting tools read it back, and MATLAB can load it too).
4. **`spm`** reads `input/`, runs the simulation, and writes to `output/` and `status.dat`.
5. **`show`**, **`status`** and the other tools in `spmpy` read `output/` and plot it.

All units are SI, with time in **years**. Stresses inside the model (basal shear stress, effective pressure, overburden) are expressed in **metres of ice**.

## 2. What you need

- **A C compiler with OpenMP**: GCC on Linux, or GCC from Homebrew on macOS. Apple's `gcc` command is really clang, which does not support OpenMP out of the box, so on a Mac install a real GCC:
  ```
  brew install gcc
  ls $(brew --prefix)/bin/gcc-*     # shows the version, e.g. gcc-15 or gcc-16
  ```
  Use that versioned name (for example `gcc-16`) as `CC` when you build (section 3).
- **Python 3.9 or newer** with NumPy, SciPy, matplotlib and Pillow. Install `spmpy` once; this installs those too:
  ```
  pip install -e spm-4.0.0/pyfiles
  ```
  (`-e` links the package to the folder, so it stays up to date with the code.) Instead of installing, you can put `spm-4.0.0/pyfiles` on `PYTHONPATH`. No MATLAB is needed.
- **A terminal**, and optionally Git or GitHub Desktop to get the code.

## 3. Building spm

Get the code (for example clone `annvrowan/spm`), then build in `spm-4.0.0/source/`:

```
cd spm-4.0.0/source
make                     # Linux: builds spm-4.0.0/spm (one level up from source/)
make CC=gcc-16           # macOS: name your Homebrew gcc
```

Other targets: `make intel` builds with the Intel oneAPI compiler (`icx`), `make debug` builds `spm-debug` with debug symbols and gprof profiling, and `make clean` removes the binaries. `sh gmake` is a shortcut for `make CC=gcc-16` (set `CC` to use another compiler: `CC=gcc-15 sh gmake`). The Makefile and the C files still say spm-3.5.3, because they are unchanged.

`spm.c` includes every other `.c` file, so only `spm.c` is compiled. Don't compile with a bare `gcc spm.c`: without `-fopenmp` and `-lm` the model either fails to link or runs on one core.

Check the build with the test case in `spm-4.0.0/test_sim` (section 4).

## 4. Your first run

**1. Run the test case.** `spm-4.0.0/test_sim/` is a complete simulation folder: a template, the topography it loads, input files written by that template, and an empty `output/`. From `spm-4.0.0`:

```
./spm test_sim
```

spm prints the number of threads, `This is spm-3.5.3` (the model code is unchanged from 3.5.3), each input file as it reads it, and `Enter time loop`. The run (1,000 years of glaciation) takes about 13 s on one core. Then check it:

```
python test_sim/check_result.py
```

It compares your run with the reference run in `test_sim/expected/` and says OK if they agree within 1%.

**2. Make your own simulation folder** outside the code folder, with empty `input` and `output` folders. spm will not create them.

```
mkdir -p ~/spm/models/test01/input ~/spm/models/test01/output
```

**3. Copy a template into it.** `spm-4.0.0/pyfiles/template.py` is the default template. It loads `synthetic_fluvial.mat`, which is in `spm-4.0.0/test_sim/`; copy that too. `test_sim/template.py` is the same set-up with glaciers, sliding and erosion switched on.

Every process is off by default, so the default template runs topography only. To grow glaciers, add these lines after `SPM = setup(L, H, nx, ny)`:

```python
SPM.mesh.doice = 1
SPM.mesh.dosliding = 1
```

**4. Make the inputs.** Run the template; it writes `input/` in the folder the template is in:

```
cd ~/spm/models/test01
python template.py               # add --plot to see the bed and the forcing
```

Check that `input/` now holds `mesh.input`, `iprop.input`, `mprop.input`, `hwprop.input`, `hprop.input`, `fprop.input`, `flexprop.input`, `parprop.input`, `meshdata.input` and `SPM.mat`.

**5. Run spm** from a terminal, giving the simulation folder as the only argument:

```
~/Documents/GitHub/spm/spm-4.0.0/spm ~/spm/models/test01
```

If an input file is missing or was written by a different version's `write`, spm stops with a message naming the file. When the run finishes, spm exits with code 0. If the ice velocity solver diverges, spm stops with a message and exit code 2 (section 6.5).

**6. Watch it run**, in the simulation folder:

```
python -m spmpy status          # time, % done, latest file, speed, finish time, health checks
```

or in Python (an interactive session, a script or a Jupyter notebook) started in the simulation folder:

```python
from spmpy import *
status()
show('time')                             # time series
show('file', 'latest', 'data', 'ice')    # map of the latest ice thickness
```

In a script, end with `import matplotlib.pyplot as plt; plt.show()` to open the figures.

## 5. Writing a template

A template is an ordinary Python script. The pattern is:

```python
import os
import numpy as np
from spmpy import setup, massbalance, write, loadmat, linspace, meshgrid, scattered_interpolant

case_dir = os.path.dirname(os.path.abspath(__file__))   # the simulation folder

# ---- grid ----
L = 40e3; H = 20e3          # domain size in x and y (m)
nx = 80;  ny = 40           # number of cells; cell size dx = L/nx, dy = H/ny
SPM = setup(L, H, nx, ny)   # all defaults

# ---- switches and parameters you change ----
SPM.mesh.doice = 1
SPM.mesh.dosliding = 1
SPM.mesh.maxtime = 5e3      # years
SPM.mesh.filetime = 100     # years between output files

# ---- climate forcing: sea-level temperature through time ----
t = [0, 5000];  T = [7, 5]
SPM.mprop.Temp = np.vstack([t, T])         # row 1 time, row 2 temperature

# ---- bed topography (ny x nx, metres) ----
x = linspace(0, L, nx); y = linspace(0, H, ny)   # see the note below on cell centres
X, Y = meshgrid(x, y)
topo = loadmat(os.path.join(case_dir, "synthetic_fluvial.mat"))   # xt, yt, zt
F = scattered_interpolant(topo["xt"], topo["yt"], topo["zt"])
SPM.data.bed = F(X, Y)

# ---- mass balance lookup table (for mtype = 2) ----
SPM = massbalance(SPM, 1, 1)               # 1 = plot it, 1 = precipitation factor

# ---- write the input files ----
write(SPM, case_dir)
```

Things to know:

- **Order matters.** Call `setup` first. Set `SPM.mprop.Temp`, `lrate`, `mPDD` and `dTa` before `massbalance`. Call `write` last.
- **Grids are `ny × nx`** NumPy arrays (rows are y, columns are x), in metres. All grids in `SPM.data` must have this size.
- **Python counts from 0.** MATLAB's `SPM.data.fixflag(:,1) = 1` (first column) is `SPM.data.fixflag[:, 0] = 1`, and the last column `(:,end)` is `[:, -1]`.
- **Two-row tables** such as `Temp`, `Mrate_h` and `Mrate_T` are 2-D arrays with one column per point: `np.vstack([t, T])` for times `t` and temperatures `T`.
- **Cell centres.** spm puts cell centres at `(j − 0.5)·dx` (column `j`, counted from 1). The example templates use `linspace(0, L, nx)`, which spaces the points `L/(nx−1)` apart, so the topography is stretched by up to half a cell. For a real DEM use `x = (np.arange(1, nx + 1) - 0.5) * dx` and the same for `y`.
- **Change the grid only through `setup`.** `setup` computes `dx`, `dy` and `hmin` from `L`, `H`, `nx` and `ny`, and makes every grid that size. Changing those after `setup` gives a wrong time step and wrong-sized grids. Call `setup` again instead.
- **Real topography.** Interpolate your DEM onto the model grid (`meshgrid` of cell coordinates, as above). For a gridded DEM, `interp2_linear(xg, yg, Z, X, Y)` does what MATLAB's `interp2(...,'linear')` does; for scattered points use `scattered_interpolant`, the counterpart of MATLAB's `scatteredInterpolant` (linear; outside the points it extrapolates the plane of the nearest edge triangle). Rasterio or GDAL can read a GeoTIFF into an array.
- **Restricting ice to a catchment.** Set `SPM.data.include` to 1 inside the catchment and 0 outside (for example with `inpolygon(X, Y, xv, yv)` from `spmpy`). Outside it, accumulation is zero and melt is 10 m/yr, so ice cannot survive there.
- **Starting ice and sediment.** `SPM.data.ice` and `SPM.data.sedi` are the initial ice and sediment thickness (m). For example, subtract an estimated sediment layer from a bed DEM and put it in `sedi`.
- **Simulation length and outputs.** `maxtime` is the run length (years), `filetime` the interval between map output files (years) and `nmoni` the interval between time-series rows (time steps).
- **MATLAB or Octave arithmetic.** NumPy rounds `linspace` and `sum` differently from MATLAB in the last bit, so `spmpy` has its own `linspace` and `meshgrid`, and `massbalance` adds the degree days in MATLAB's order. The inputs then match those the MATLAB mfiles write. `spmpy.set_compat("octave")` follows GNU Octave instead; `test_sim/template.py` uses it because the test inputs were written with Octave.

## 6. Processes and their parameters

Each process is switched on with a `SPM.mesh.do…` flag (1 = on, 0 = off). All are off by default. Full tables of the parameters are in [section 7](#7-parameter-reference).

### 6.1 Time stepping

The time step `dt` is set by the ice flow: `dt = ct · hmin / (maxspeed + 1)`, capped at `maxdt` (years), where `hmin` is the smaller cell size and `maxspeed` the fastest ice speed (m/yr). Without ice (`doice = 0`) the time step stays at `maxdt`. The first step is very short (`maxdt/1000`) so that it does not apply a large step of mass balance before the ice velocities are known. If the ice model becomes unstable (velocities blow up, ice thickness checkerboards), lower the relaxation constants first (section 6.5), then `ct` or `maxdt`.

Map files are written every `filetime` years of model time, on the times `filetime`, 2·`filetime`, … (to within one time step).

### 6.2 Climate forcing

`SPM.mprop.Temp = np.vstack([t, T])` is the **sea-level** air temperature (°C) through model time `t` (years). spm interpolates linearly between the points and holds the first value before the first time and the last value after the last time (before 3.5.3 it extrapolated after the last time). A single column (`[0; 7]`) gives a constant climate. Time series such as Holocene temperature stacks or a benthic δ¹⁸O record can be converted to temperature and used here.

Air temperature in each cell is `T0 − lrate · (z + dhice · H)`, where `z` is the bed-plus-sediment surface, `H` the ice thickness, `lrate` the lapse rate in **°C per metre** (0.006 = 6 °C/km) and `dhice` how much of the ice thickness counts towards elevation (1 = the ice surface). There is also a small built-in cooling towards larger x of 5 × 10⁻⁶ °C per metre (0.2 °C across a 40 km domain).

### 6.3 Glacier mass balance (`mprop.mtype`)

| mtype | Mass balance from | You set |
|---|---|---|
| 1 | **Elevation.** Linear interpolation in a table of elevation against net balance; positive values are accumulation, negative values melt. | `SPM.mprop.Mrate_h = np.array([[h1, h2, …], [b1, b2, …]])` (m; m ice/yr) |
| 2 (default) | **Temperature (positive degree days).** Accumulation and melt are looked up from the cell's air temperature in the table `Mrate_T = [T; accumulation; melt]`, which `massbalance` builds from `mPDD` and `dTa`. Accumulation is multiplied by the `SPM.data.precip` grid. | `Temp`, `lrate`, `mPDD`, `dTa`, `SPM.data.precip`; then call `massbalance(SPM, plot, precipfactor)` |
| any other value | **A fixed grid.** `SPM.data.mrate` (m ice/yr) is used directly: positive is accumulation, negative is melt. Use this for balance fields from a climate or energy-balance model. | `SPM.data.mrate` |

`massbalance` models a sinusoidal year with amplitude `dTa` (°C). Accumulation is the fraction of frost days times the precipitation factor (normalised to 1 m/yr). Melt is `mPDD × PDD` (m per °C-day). It prints the ELA implied by the current sea-level temperature and, with the plot flag set to 1, plots melt, accumulation and balance against temperature and elevation.

Accumulation is capped at `maxacc` (m/yr). Mass balance is applied to every cell in `include`, glaciated or not, so balance values measured on glaciers have to be scaled to apply over the whole catchment.

**Debris-covered ice.** With `dodebrisablation = 1` (and particles carrying surface debris), surface melt is reduced to `melt · Ldebris / (Ldebris + hs)`, where `hs` is the surface debris thickness (m) and `Ldebris` the characteristic thickness (m).

### 6.4 Avalanching (`doavalanche`)

Snow that falls on slopes steeper than `avaslope` (a **gradient**, rise over run; 0.25 ≈ 14°), or where the surface curvature is below `avacurv`, is moved down the steepest path until it comes to rest. This feeds ice from steep headwalls into valley floors and can form glaciers below the ELA.

### 6.5 Ice flow and sliding (`doice`, `dosliding`, `slidingmode`)

iSOSIA solves for depth-averaged ice velocity with longitudinal and transverse stresses included. The solver iterates the stress and velocity fields until they change by less than 10⁻³ (relative), up to `maxitt_v` velocity and `maxitt_s` stress iterations per time step.

**Relaxation constants.** Each iteration moves the velocity, stress and sliding only part of the way to their new values: `ifac`, `sfac` and `vbfac` (1 = no relaxation). Too large a value makes the solver diverge; too small a value makes it slow. The defaults (`ifac` 0.1, `sfac` 0.3, `vbfac` 0.1) are safe for 500 m grids with valley glaciers a few hundred metres thick, such as the test case. The safe `ifac` and `vbfac` fall roughly with the square of the cell size, and also fall for thicker or steeper ice:

| Grid | `ifac` | `sfac` | `vbfac` | Tested on |
|---|---|---|---|---|
| 500 m | 0.1 | 0.3 | 0.1 | test_sim, 4,240 yr |
| 500 m, thick ice | 0.05 | 0.3 | 0.1 | test_sim with orographic precipitation (0.1 diverged) |
| 100 m | 0.008 | 0.3 | 0.004 | Khumbu, 30 yr |
| 50 m | 0.002 | 0.02–0.3 | 0.001 | Miage |

A starting rule is `ifac ≤ 0.2·(dx/500 m)²` and `vbfac ≤ 0.1·(dx/500 m)²`. `sfac` 0.3 has worked at every grid size tested; 0.5 is faster at 500 m but stalls at 100 m. Watch column 4 of `tseries.dat` (velocity iterations per step): if it climbs towards `maxitt_v`, halve `ifac`. If the solver diverges anyway, spm stops with `The velocity solver has diverged` and the model time; lower `ifac` (and `vbfac`) and run again. Values of 0.5 or more are never safe.

The ice flow law constant is `gamma` The ice flow law constant is `gamma` (default `1e-16·(ρ g)³`, equivalent to A = 10⁻¹⁶ Pa⁻³ yr⁻¹ with n = 3).

With `dosliding = 1` the basal sliding speed `vb` (m/yr) is computed from the basal shear stress `τ` (metres of ice) with one of five laws:

| slidingmode | Law | Sliding speed | Coefficient | Suggested `iprop.Cs` |
|---|---|---|---|---|
| 0 | Weertman | `Cs · τ²` | `Cs` | 0.1 |
| 1 | Budd (effective pressure) | `Cs · τ² / (N + 1)` | `Cs` | 3 |
| 2 (default) | Schoof (bounded by Iken's limit) | `L0 · τ³ / β`, with `β = C³ − (τ/(N+1))³`, not less than `minbeta` | `C`, `L0`, `minbeta` (Cs not used) | – |
| 3 | Cavity | `Cs · τ³ / (1 − SLf)` | `Cs` | 1e-3 |
| 4 | Cavity with water pressure on the lee side | `Cs · (τ + Pw · slope)³ / (1 − SLf)` | `Cs` | 1e-3 |

`N` is the effective pressure, `Pw` the water pressure and `SLf` the fraction of the bed that is separated from the ice (cavities), all from the hydrology model. Modes 3 and 4 need `doglacialhydrology = 1`. Without hydrology, spm sets water pressure to 80% and effective pressure to 20% of the ice overburden.

Sliding is tapered to zero in thin ice: below 10 m ice it scales with `H/10` and is zero below 1 m (mode 3 uses 100 m and 10 m). With `coldbased = 1`, sliding is multiplied by the fraction of the bed at the melting point from the thermal model, so frozen beds do not slide.

`SPM.data.Cs` (the grid spm reads) is filled from the single value `SPM.iprop.Cs` by `write`, so set `SPM.iprop.Cs`.

**Comparing with observed velocity.** `sliding` and `deformation` in the output are depth-averaged speeds. Surface velocity is about `sliding + 1.25 × deformation` for n = 3 (the surface deformation speed is (n+2)/(n+1) times the depth average).

### 6.6 Ice temperature

Every 10 time steps spm solves a 1-D vertical heat equation in each ice column, with the surface temperature (air temperature, but not above 0 °C under more than 10 m of ice), geothermal heat flux `qb` (W/m²), strain and frictional heating, conductivity `ki`, density `rho`, heat capacity `cp` and latent heat `latentheat`. It gives the basal temperature `Tb`, basal melt `bmelt` and the warm-bed fraction `sfac` used by `coldbased`.

### 6.7 Subglacial hydrology (`doglacialhydrology`)

Surface melt (scaled by `a2w`), basal melt and internal melt are routed beneath the ice, from the highest to the lowest ice surface (the routing follows the ice surface, not the hydraulic potential). Water that reaches a cell with 10 m of ice or less leaves the system. The routed water gives the water flux, water pressure, effective pressure and the bed separation fraction used by the cavity sliding laws and quarrying. The parameters describe cavities (`S0`, `Ls`, `alpha`, `kmin`), channels (`A0`, `Lc`) and the cavity (step) height as a function of the bed slope along the sliding direction (`kh`, `h0`, `ds`, `ss0`); `minqw` is the smallest water flux used.

### 6.8 Glacial erosion (`doglacialerosion`)

Glacial erosion happens only where the ice slides faster than 0.01 m/yr and the cell is not at the ice margin. Rates are in m/yr of bedrock, and each is scaled by `sqrt(1 + bed slope²)` to give vertical lowering.

- **Quarrying:** `Kq · pe · ub · (s + 0.55)`, where `ub` is the sliding speed, `pe = 0.01 · (N_overburden − 0.25 · Pw)` limited to 0–3, and `s` the bed slope in the sliding direction limited to 1. There is no quarrying on lee faces steeper than s = −0.55. `Kq` is set with `SPM.iprop.Kq`.
- **Abrasion without particles:** `Ka · τ · ub^ap`, with `Ka` from `SPM.iprop.Ka` and the sliding exponent `ap`.
- **Abrasion with particles** (`doparticles = 1`): `Ka · afac · ub²`, where `afac` is a tool factor from the particles in the cell (not less than `minefac`). Abrasion then depends on the debris that quarrying has produced.
- Each rate is **capped at `iprop.maxerate`** (default 0.1 m/yr; abrasion and quarrying separately). If many cells sit at the cap, lower `Ka` or `Kq`.
- With particles on, quarried material is added to the cell's sediment and can be picked up by particles; abraded material is assumed to leave the system.
- `iprop.mf` (bedrock fracture density) is read but not yet used.

`Ka`, `Kq` and `Cs` are uniform: `write` builds the grids `SPM.data.Ka`, `Kq` and `Cs` from `SPM.iprop.Ka`, `Kq` and `Cs` every time it runs, so grids edited in a template are replaced. Set the `iprop` values.

### 6.9 Hillslopes

- **Bedrock hillslope erosion (`dohillslopeerosion`).** Bedrock above a critical gradient erodes at a rate set by `hprop.Ke`. The critical gradient is `SPM.data.phi`, which `write` sets everywhere to `hprop.sc`. With `dosediment = 1` the eroded rock becomes sediment downslope.
- **Sediment transport (`dohillslope` together with `dosediment`).** Non-linear diffusion of sediment: diffusivity `Ks / (1 − (S/sc)²)`, where `S` is the surface gradient and `sc` the critical gradient. Sediment is capped at `hprop.maxsedi` (m). With particles on, particles on hillslopes are moved by the same process.
- **Weathering (`doweathering`).** Bedrock under less than 10 m of ice is turned into sediment at `Kw · exp(−sedi/Ls)` (m/yr), so a thick sediment cover protects the bedrock.
- **Landslides (`dolandslide`).** Each time step, `Nc` random cells are tested for failure with a Culmann-type criterion using cohesion `hprop.gamma` and a friction angle `atan(phi)` (about 35° with the default `sc` = 0.7, since `write` fills `phi` with `sc`). Two limitations: the failure probability is per time step, not per year, so landslides are more frequent when the ice is fast and the time step short; and the failed rock is removed from the bed without becoming sediment. Test this process before relying on it (section 12).

### 6.10 Rivers (`dofluvial`)

Rain at `fprop.pr` (m/yr) is routed down the steepest-descent network, which is updated every 10 steps. Channel width is `kw · sqrt(Qw)`. Sediment transport capacity follows a Meyer-Peter–Müller type law with grain size `Dg`, grain density `rho_s`, critical Shields stress `tau_c` and scaling `Kt`. Where the river has spare transport capacity and the shear stress exceeds `tau_c`, bedrock is eroded at a rate scaled by `fprop.Ke` and reduced by sediment cover. Cells with `fixflag = 1` act as base level (see 6.14).

### 6.11 Periglacial erosion (`doperiglacial`)

Frost cracking erodes bedrock in cells with less than `pgprop.maxsedi` of sediment and less than `pgprop.maxice` of ice, at a rate from a lookup table of erosion against mean annual temperature. `write` reads that table (`T0v`, `CiT`) from `input/periglacial_input.mat`, which you must put in the simulation's `input/` folder when the process is on. It is not needed otherwise.

### 6.12 Flexural isostasy (`doisostasy`)

Every `ncall` steps the lithosphere responds elastically to changes in ice and rock load, with elastic thickness `Te` (m), eroded-rock density `rho_r` and asthenosphere density `rho_a` (kg/m³). The output `isostasy` is the cumulative uplift or subsidence (m).

### 6.13 Orographic precipitation (`doorographic`)

Precipitation is modified by topography with smoothing length `dL` (m) and constants `precip`, `cp` and `ch`, updated every `flexprop.ncall` steps.

### 6.14 Boundaries, `fixflag` and `include`

- **`SPM.data.fixflag`** (integer grid, 0 or 1) marks base-level cells. Where it is 1, rivers do not erode or deposit, and periglacial erosion does not act; water and sediment leave the domain there. `setup` sets it to 0 everywhere, and since 3.5.2 `write` no longer sets the first column for you. Set base-level cells in the template before `write`, for example `SPM.data.fixflag[:, 0] = 1` for the left edge (first column).
- **Sediment** in the first column (x = 0, the left edge) is set to zero every time step, whatever `fixflag` says.
- **Ice** cannot flow out of the domain: there is no ice flux across the domain edges, so glaciers that reach an edge pile up there. Keep glaciers away from the edges.
- **`SPM.data.include`** limits where mass balance applies (see section 5).

### 6.15 Sediment and Lagrangian particles

With `dosediment = 1`, spm tracks a sediment thickness grid (`sedi`, m) moved by hillslope and river processes.

With `doparticles = 1`, sediment on and in the glacier is carried by Lagrangian particles, which is how spm moves debris through ice:

- A particle forms in a cell when the sediment thickness exceeds `parprop.minsedi` (m). Each particle carries up to `parprop.maxsedi` (m) of sediment, and a cell holds at most `parprop.maxp` particles. `npmax` is the total number of particles allowed (memory scales with it; 10⁶ is practical).
- Particles move with the ice where it is thicker than `parprop.minice` (m), in 3-D: each has a burial fraction `bf` (0 at the ice surface, 1 at the bed). Off the ice they move with hillslope transport.
- Particles carry their sediment, ¹⁰Be concentration, place and time of formation, age, distance travelled and an inherited erosion rate (for cosmogenic nuclide calculations).
- With particles on, surface debris from particles reduces melt (`dodebrisablation`), and particles at the bed supply the tools for abrasion (6.8).
- When too many particles share a cell, they are merged at random. Particles are killed at the domain edges and in pits. Killed particles put their sediment back into `sedi` if `dodeposit = 1`; otherwise their sediment leaves the model.
- Sediment carried by particles is not also in the `sedi` grid, so the total sediment is `sedi` plus the particle sediment.

### 6.16 Time series at chosen cells (`docelldata`)

With `docelldata = 1`, spm writes bed elevation, sediment, air temperature, periglacial erosion rate and total periglacial erosion at up to 100 chosen cells every `nmoni` steps to `output/celldata.dat`. Pick the cells with `makenodelist` (click on a map from `show`; it saves `input/nodelist.mat`), or write `nodelist.mat` yourself (for example with `spmpy.savemat`) with two column vectors: `nnx` (1-based column, x) and `nny` (1-based row, y). `write` checks that every cell is inside the grid and writes `input/cellnumbers.input`. Nodelists made before 3.5.2 had rows and columns swapped: make them again.

## 7. Parameter reference

Defaults are those in `setup`. Units: m, years, °C, kg, Pa unless stated; "m ice" means stress in metres of ice.

### `SPM.mesh` – grid, timing and switches

| Name | Default | Meaning |
|---|---|---|
| `L`, `H` | (setup argument) | Domain size in x and y (m) |
| `nx`, `ny` | (setup argument) | Number of cells in x and y |
| `dx`, `dy`, `hmin` | computed | Cell size (m) and the smaller of the two |
| `ct` | 0.1 | Time step scaling factor (Courant number) |
| `maxtime` | 1e4 | Length of the simulation (yr) |
| `filetime` | 200 | Time between map output files (yr) |
| `maxdt` | 10 | Maximum time step (yr) |
| `nmoni` | 100 | Time steps between rows of `tseries.dat` and `celldata.dat` |
| `gravity` | 9.81 | m/s² |
| `slidingmode` | 2 | Sliding law, 0–4 (section 6.5) |
| `coldbased` | 0 | 1 = no sliding where the bed is frozen |
| `maxb`, `maxs` | 10 | Maximum bed and ice surface gradient used by the ice model |
| `doice` | 0 | Glaciers |
| `dosliding` | 0 | Basal sliding |
| `doglacialhydrology` | 0 | Subglacial hydrology |
| `doglacialerosion` | 0 | Quarrying and abrasion |
| `doavalanche` | 0 | Snow avalanching |
| `dodebrisablation` | 0 | Debris reduces surface melt |
| `dofluvial` | 0 | Rivers |
| `dohillslope` | 0 | Hillslope sediment transport (needs `dosediment`) |
| `dohillslopeerosion` | 0 | Bedrock hillslope erosion |
| `doweathering` | 0 | Sediment production from bedrock |
| `dolandslide` | 0 | Bedrock landslides |
| `doperiglacial` | 0 | Frost-cracking erosion (needs `input/periglacial_input.mat`) |
| `doisostasy` | 0 | Flexural isostasy |
| `doorographic` | 0 | Orographic precipitation |
| `dosediment` | 0 | Sediment layer |
| `doparticles` | 0 | Lagrangian particles |
| `dodeposit` | 0 | Killed particles add their sediment to `sedi` |
| `docelldata` | 0 | Time series at chosen cells (needs `input/nodelist.mat`) |

### `SPM.iprop` – ice and glacial erosion

| Name | Default | Meaning |
|---|---|---|
| `gamma` | 1e-16·(910·9.81)³ | Ice flow constant |
| `gamma0` | 1e-2 | Regularisation of viscosity at low stress |
| `Cs` | 1 | Sliding coefficient for modes 0, 1, 3, 4. Set it to suit the mode (section 6.5) |
| `C`, `L0`, `minbeta` | 0.42, 4e-4, 0.02 | Schoof sliding parameters (mode 2) |
| `ki` | 2.14 | Thermal conductivity of ice (W/m/K) |
| `rho` | 910 | Ice density (kg/m³) |
| `cp` | 2000 | Heat capacity of ice (J/kg/K) |
| `latentheat` | 334000 | Latent heat of fusion (J/kg) |
| `ifac`, `sfac`, `vbfac` | 0.1, 0.3, 0.1 | Relaxation factors for velocity, stress and sliding (section 6.5) |
| `maxitt_v`, `maxitt_s` | 500, 100 | Maximum velocity and stress iterations |
| `Kq` | 1.0 | Quarrying coefficient |
| `Ka` | 1e-3 | Abrasion coefficient |
| `ap` | 2.0 | Sliding exponent for abrasion without particles |
| `minefac` | 1e-6 | Minimum tool factor for abrasion with particles |
| `mf` | 2.0 | Bedrock fracture density (read, not yet used) |
| `maxerate` | 0.1 | Cap on the abrasion rate and on the quarrying rate, each (m/yr) |

### `SPM.mprop` – climate and mass balance

| Name | Default | Meaning |
|---|---|---|
| `mtype` | 2 | Mass balance method (section 6.3) |
| `Temp` | [0; 10] | Sea-level temperature time series [t; T] (yr; °C) |
| `lrate` | 0.006 | Lapse rate (°C/m) |
| `dhice` | 1.0 | Fraction of ice thickness added to elevation for temperature |
| `mPDD` | 1e-3 | Degree-day melt factor (m/°C/day), used by `massbalance` |
| `dTa` | 8.0 | Amplitude of the seasonal temperature cycle (°C), used by `massbalance` |
| `Mrate_h` | [1000 4000; −1 1] | Elevation–balance table for mtype 1 |
| `Mrate_T` | [−10 10; 1 1; 1 1] | Temperature–accumulation–melt table for mtype 2. The default gives accumulation = melt everywhere, so call `massbalance` to make a real table |
| `maxacc` | 10 | Maximum accumulation rate (m/yr) |
| `avaslope` | 0.25 | Steepest stable snow slope (gradient) |
| `avacurv` | −0.1 | Lowest stable surface curvature for snow |
| `qb` | 0.045 | Geothermal heat flux (W/m²) |
| `Ldebris` | 0.4 | Characteristic debris thickness for melt reduction (m) |
| `dL`, `precip`, `cp`, `ch` | 10e3, 1, 2e-3, 1e-6 | Orographic precipitation |

### `SPM.hwprop` – subglacial hydrology

| Name | Default | Meaning |
|---|---|---|
| `a2w` | 1 | Fraction of surface melt that reaches the bed |
| `kh`, `h0`, `ds`, `ss0` | 0.1506, 0.1, 0.25, 0.3 | Cavity height against sliding slope (the `htest.m` named in the original setup is not included) |
| `kmin` | 1e-7 | Minimum transmissivity of cavities |
| `alpha` | 0.7 | Cavity area scaling |
| `Ls` | 4 | Cavity spacing (m) |
| `Lc` | 200 | Channel spacing (m) |
| `S0` | 0.1 | Minimum cavity size (m) |
| `A0` | 0.1 | Minimum channel cross-section (m²) |
| `minqw` | 1e-4 | Minimum water flux |

### `SPM.hprop` – hillslopes

| Name | Default | Meaning |
|---|---|---|
| `Ks` | 0.01 | Sediment diffusivity (m²/yr) |
| `sc` | 0.7 | Critical gradient; also fills `data.phi` (section 6.9) |
| `Ke` | 1e-3 | Bedrock hillslope erosion coefficient |
| `Kw` | 1e-4 | Weathering rate of bare bedrock (m/yr) |
| `Ls` | 1.0 | Sediment thickness that reduces weathering by 1/e (m) |
| `gamma` | 1 | Landslide strength (cohesion term) |
| `Nc` | 20 | Cells tested for landslides per step |
| `maxsedi` | 10 | Maximum sediment thickness (m) |

### `SPM.fprop` – rivers

| Name | Default | Meaning |
|---|---|---|
| `pr` | 1.0 | Precipitation for runoff (m/yr) |
| `rho_s` | 2900 | Grain density (kg/m³) |
| `Dg` | 0.01 | Grain size (m) |
| `kw` | 10 | Channel width factor (width = kw·√Q) |
| `tau_c` | 0.01 | Critical Shields stress |
| `Kt` | 11.1 | Transport capacity factor |
| `Ke` | 1e-3 | Bedrock erosion coefficient |

### `SPM.flexprop` – isostasy

| Name | Default | Meaning |
|---|---|---|
| `Te` | 10e3 | Elastic thickness (m) |
| `rho_r` | 2800 | Density of eroded rock (kg/m³) |
| `rho_a` | 3250 | Density of asthenosphere (kg/m³) |
| `ncall` | 10 | Steps between isostasy (and orographic) updates |

### `SPM.parprop` – particles

| Name | Default | Meaning |
|---|---|---|
| `npmax` | 1e6 | Maximum number of particles |
| `minice` | 10 | Minimum ice thickness for particles to move with the ice (m) |
| `minsedi` | 0.05 | Sediment thickness needed to form a particle (m) |
| `maxsedi` | 0.2 | Maximum sediment per particle (m) |
| `maxp` | 200 | Maximum particles per cell |

### `SPM.pgprop` – periglacial

| Name | Default | Meaning |
|---|---|---|
| `rho_b`, `rho_s` | 2900, 2000 | Bedrock and sediment density (kg/m³) |
| `Ke` | 1e-3 | Periglacial erosion coefficient |
| `maxsedi` | 10 | No frost cracking under more sediment than this (m) |
| `maxice` | 10 | No frost cracking under more ice than this (m) |

### `SPM.data` – grids (`ny × nx`)

| Name | Default | Meaning |
|---|---|---|
| `bed` | 0 | Bedrock elevation (m) |
| `ice` | 0 | Initial ice thickness (m) |
| `sedi` | 0 | Initial sediment thickness (m) |
| `precip` | 1 | Precipitation factor multiplying accumulation |
| `include` | 1 | 1 = mass balance applies, 0 = ice-free zone |
| `mrate` | 0 | Fixed mass balance for mtype other than 1 or 2 (m/yr) |
| `fixflag` | 0 | Base-level cells (1); set them in the template (section 6.14) |
| `CNprod` | 4 | ¹⁰Be surface production rate (atoms/g/yr) for particles |
| `atten` | 150 | Cosmogenic attenuation length (g/cm²) |
| `phi`, `Ka`, `Kq`, `Cs` | from `hprop.sc`, `iprop.Ka/Kq/Cs` | Rebuilt as uniform grids by `write` |

## 8. Output files

All are in the simulation folder.

### `status.dat`

One line: model time (yr), percent done, number of the latest map file. `status()` prints it.

### `output/tseries.dat`

One row every `nmoni` time steps, 31 columns:

| # | Quantity | # | Quantity |
|---|---|---|---|
| 1 | Time (yr) | 17 | Minimum bed elevation (m) |
| 2 | Time step dt (yr) | 18 | Maximum bed elevation (m) |
| 3 | Mean ice thickness over the domain (m) | 19 | Mean hillslope erosion rate (m/yr) |
| 4 | Mean number of velocity iterations | 20 | Mean landslide erosion rate (m/yr) |
| 5 | Maximum depth-averaged ice speed (m/yr) | 21 | Mean abrasion rate (m/yr) |
| 6 | Mean periglacial erosion rate (m/yr) | 22 | Mean isostatic displacement (m) |
| 7 | Mean periglacial sediment flux | 23 | Mean sediment thickness (m) |
| 8 | Mean hillslope sediment flux | 24 | Hydrology iterations (always 0) |
| 9 | Mean quarrying rate (m/yr) | 25 | Mean effective pressure under ice (m ice; needs hydrology) |
| 10 | Sea-level temperature (°C) | 26 | Unused (always 0) |
| 11 | Unused (always 0) | 27 | Unused (always 0) |
| 12 | Cumulative mean ice from mass balance (m) | 28 | Mean weathering rate (m/yr) |
| 13 | Mean number of stress iterations | 29 | Total number of particles |
| 14 | Mean fluvial sediment flux | 30 | Active particles |
| 15 | Number of ice-covered cells | 31 | Inactive particles |
| 16 | Mean bed elevation (m) | | |

Columns 3 and 12 should follow each other; if column 3 falls below column 12, ice is being lost other than by surface mass balance (for example at the domain edge or by basal melt).

### `output/output<N>.dat`

A map file every `filetime` years; `output0.dat` is the initial state, and a run of `maxtime` years ends with file `maxtime/filetime`. Read one with `d = load_output(N)` (fields `d.bed`, `d.ice` ...; section 9). The main fields (all `ny × nx`) are:

| Field | Meaning |
|---|---|
| `bed`, `ice`, `sediment` | Bed elevation, ice thickness, sediment thickness (m) |
| `sliding`, `deformation` | Depth-averaged sliding and deformation speed (m/yr) |
| `vx`, `vy` | Ice velocity on cell faces (m/yr); `vx` is `ny × (nx+1)`, `vy` is `(ny+1) × nx` |
| `ts`, `tn`, `te` | Basal shear stress, normal stress and effective pressure (m ice) |
| `accrate`, `massb` | Accumulation rate and effective mass balance (m/yr) |
| `quarrying`, `abrasion` | Cumulative quarrying and abrasion (m) |
| `hillslope`, `periglacial`, `weathering` | Cumulative erosion by each process (m) |
| `isostasy` | Cumulative isostatic displacement (m) |
| `Ta`, `Tb`, `Ts` | Air, basal and surface temperature (°C) |
| `bmelt` | Basal melt rate (m/yr; negative is melting) |
| `sfac` | Fraction of the bed at the melting point |
| `Pw`, `qw`, `SLf`, `Ac` | Water pressure (m), water flux, bed separation, channel area (hydrology) |
| `ssedi`, `msedi`, `bsedi` | Particle sediment at the surface, in the middle and at the base of the ice (m) |
| `sN10` | ¹⁰Be in surface debris |
| `particles` | Number of particles in each cell |
| `icemargin`, `bslope`, `slidingslope` | Ice margin flag, bed slope, bed slope along the sliding direction |

`spmpy.OUTPUT_FIELDS` lists every field, in file order, with a description.

### `output/particles<N>.dat`

Written with each map file when `doparticles = 1`. `load_particles` reads it into `xp, yp, zp` (position, m), `bf` (burial fraction), `sedi`, `N10`, `bx, by` (where it formed), `birthday`, `age` (yr), `dl` (distance travelled, m), `vx, vy, vz` and `erate`.

### `output/celldata.dat`

With `docelldata = 1`: time, then five values per chosen cell (bed, sediment, air temperature, periglacial erosion rate, total periglacial erosion).

### `input/SPM.mat`

The full `SPM` structure as written. `SPM = load_spm()` loads it (MATLAB's `SPMload` reads it too); every plotting tool uses it to get the grid size.

## 9. Looking at the results

Run these in Python with the simulation folder as the working folder (or pass `case_dir="path/to/simulation"` to any of them). They are all in `spmpy`, so start with `from spmpy import *`. The options work as in the MATLAB versions, either as a list of names and values (`show('file', 12, 'data', 'sliding')`) or as keyword arguments (`show(fnr=12, data='sliding')`). Each function's help (`help(show)`) lists everything.

### Progress and time series

```python
status()
show('time')
```

`python -m spmpy status` does the same as `status()` from a terminal. `show('time')` plots nine panels from `tseries.dat`: temperature forcing, solver iterations, time step, mean ice thickness, maximum ice speed, mean effective pressure, erosion rates (log scale), bed elevation and particle numbers. A time step that keeps falling or iteration counts at their maximum mean the ice solver is struggling.

### Maps

```python
show('file', 'latest', 'data', 'ice')                   # ice thickness on the topography
show('file', 12, 'data', 'sliding')                     # file 12
show('file', 'latest', 'data', 'sliding+deformation')   # any expression of output fields
show('file', 'latest', 'data', 'ice', 'dlim', [0, 300]) # fixed colour range
show('file', 'latest', 'contours', 'ncon', 30)          # bed with 30 contours
show('frame', 'file', 'latest', 'data', 'ice')          # 3-D oblique view (what makeframe did)
show('frame', 'file', 'latest', 'data', 'abrasion+quarrying', 'view', [190, 40])
```

`'data'` takes any expression of the fields in section 8 (with NumPy as `np`, for example `'np.log10(sliding+1)'`). Other options: `'withice'`, `'icethick'`, `'iceonly'`, `'withsedi'`, `'contours'`, `'ncon'`, `'dlim'`, `'tlim'` (topography colour range), `'view'` ([azimuth, elevation]), `'hx'` (vertical exaggeration), `'flowlines'`, `'particles'`, `'nocbar'`, `'noclose'` (keep earlier figures) and `'jpg'` (save the frame as `flic/flic<N>.jpg`). `'frame'` sets the old `makeframe` defaults (view [190, 40], a new figure, `'icethick'` and `'iceonly'`); options given as well override them. `show('file', -1)` shows the initial bed from `SPM.mat`. `show` returns `ice, bed`.

Points to know:

- `show` draws only ice thicker than 10 m (`minice=10`); thinner ice is drawn as bare ground.
- With `'iceonly'` (and `'frame'`), data are coloured only on ice. Leave it out for ice-free fields such as `hillslope`, `weathering` or `periglacial`.
- The maps are matplotlib 3-D surfaces. Colours and their scaling are those of the MATLAB version; the lighting is approximated, so the relief shading looks similar but not identical. matplotlib is slower than MATLAB for large grids: pass `stride=2` (or more) to draw every second cell while exploring.

### Other tools

| Tool | Use |
|---|---|
| `movieframe(fnrs, ...)` | One 3-D frame per output file for animations, saved in `./flic/`; settings as keyword arguments or name/value pairs |
| `hypsometry('file', n)` | Initial and current hypsometry, and erosion rate by process in each elevation band |
| `flowlines(n)`, `addflowlines()`, `showflines()` | Ice flowlines from the velocity field of output file `n`, and plots of them |
| `makenodelist()` | Pick cells for `docelldata` by clicking on a map (or pass `points=[(x, y), ...]`) |
| `moraine(n)`, `parhist(n)` | Particle ¹⁰Be along a moraine (need a moraine line file, `mmoraine.mat`, and for `moraine` and `showflines` sample points in `CNpoints.mat`) |
| `makecmap()`, `interpcol()` | Colour maps used by `show` and `movieframe` |

Figures that the MATLAB tools saved as `.fig` are saved as `.png`. `flines.mat`, `nodelist.mat` and `SPM.mat` have the same layout as the MATLAB ones, so MATLAB and Python can read each other's files.

### Reading output into Python

```python
from spmpy import *
SPM = load_spm()                         # input/SPM.mat (SPMload)
d = load_output('latest')                # output/output<N>.dat (loaddata): d.bed, d.ice, d.vx ...
p = load_particles('latest')             # output/particles<N>.dat (loadparticles): p.xp, p.N10 ...
ts = load_tseries()                      # output/tseries.dat: column k of section 8 is ts[:, k-1]
```

### Useful calculations

```python
import numpy as np
from spmpy import *
SPM = load_spm(); d = load_output('latest')
cellarea = SPM.mesh.dx * SPM.mesh.dy              # m^2
I = d.ice > 10                                    # ignore thin patches
area_km2 = I.sum() * cellarea / 1e6
volume_km3 = d.ice[I].sum() * cellarea / 1e9
surf_speed = d.sliding + 1.25 * d.deformation     # approximate surface velocity (m/yr)
```

For the glaciological ELA, find where `massb` changes sign along the glacier surface (for example interpolate the surface elevation `bed+sediment+ice` where `massb` crosses zero) rather than looking for cells where `massb == 0` exactly. `massbalance` prints the climatic ELA for the starting temperature.

## 10. Running on a server or HPC

- spm uses all the cores OpenMP gives it. Set the number of threads with `export OMP_NUM_THREADS=12` (or your scheduler's equivalent) before starting it; spm prints the number it uses. Use the number of physical cores: on a 4-core machine, 8 threads ran 1.9× slower than 4.
- Build spm on the machine that runs it (load a GCC module, then `make` in `source/`).
- On a server without a scheduler, keep a run going after you log out with `nohup`:
  ```
  nohup sh -c 'time spm-4.0.0/spm models/test01' > models/test01/run.log 2>&1 &
  ```
- On a cluster, put the same command in a job script for its scheduler (Slurm, PBS) and request memory: particles and large grids need more.
- Make the inputs with Python on your own computer and copy the simulation folder across (`scp -r`), or install `spmpy` on the server and run the template there. `python -m spmpy status run_folder` checks on a run from a terminal.
- spm exits with code 0 when a run finishes and with a non-zero code when it stops on an error, so job scripts can test `$?`.
- As a rough guide, the cost per model year grows as (1/cell size)⁵: four times the cells, half the time step and (with `ifac` scaled as in section 6.5) four times the iterations per step. Halving the cell size costs about 32 times as much. Try a coarse grid first.

## 11. Tips and troubleshooting

- **Start small.** Use a coarse grid and short `maxtime` to check the setup, then refine.
- **Turn processes on one at a time** and check `show('time')` after each.
- **Rewrite the inputs after every change** to the template: spm only reads `input/`.
- **"Cannot open file …/input/…"** means the inputs were not written, the path to the simulation is wrong, or a process that needs an extra file is on (`periglacial_input.mat`, `nodelist.mat`).
- **"could not open file for writing"** at the start means the `output/` folder is missing.
- **Inputs made with another version.** Always write inputs with the `write` from the same spm version as the executable (spm-4.0.0 reads the same inputs as 3.5.3 and 3.5.2); spm stops if the files don't match what it expects.
- **No ice forms.** Check the ELA printed by `massbalance`, the sign of the mass balance, `include`, and that `doice = 1`. With mtype 2, `Temp` is the sea-level temperature: raise or lower it to move the ELA (about 1 / `lrate` metres per °C).
- **Erosion rates stuck at `maxerate`** (0.1 m/yr by default) in many cells mean the erosion cap is active; lower `Ka` or `Kq`.
- **"The velocity solver has diverged"**, or a time step that falls to tiny values with iteration counts at `maxitt_v`: lower `ifac` and `vbfac` (section 6.5).
- **Sliding is far too fast or too slow** after changing `slidingmode`: set `iprop.Cs` for that law (6.5).
- **Figures don't appear** when you run a script: end it with `import matplotlib.pyplot as plt; plt.show()`. In Jupyter, use `%matplotlib widget` (ipympl) to rotate 3-D maps.

## 12. Known limitations

These are features of the current code that can affect results. They are on the list for later versions.

- **Landslides** (`dolandslide`): the failure probability is applied per time step, so landslide frequency depends on the time step; failed rock is removed rather than turned into sediment; isostasy does not include landslide, weathering or river erosion.
- **Particles**: particle velocities are interpolated from points half a cell away from where they belong; a cell can briefly hold `maxp + 1` particles.
- **Hillslopes**: sediment can become very slightly negative (about −10⁻⁶ m), and hillslope sediment transport also acts under ice.
- **Built-in settings** that are not inputs: a cooling of 5 × 10⁻⁶ °C per metre towards larger x; zero sediment in the first column every step; moisture for orographic precipitation always comes from the west (small x), and orographic precipitation is updated every `flexprop.ncall` steps (`ncall` must not be 0); isostasy is 1-D, from the across-domain (y) average of the load, with Young's modulus 10¹¹ Pa and Poisson's ratio 0.25; ice thinner than 5 m does not deform.
- **Relaxation constants** must be set by hand for each grid and glacier size (section 6.5).

## 13. References

- Egholm DL, Knudsen MF, Clark CD, Lesemann JE (2011) Modeling the flow of glaciers in steep terrains: The integrated second-order shallow ice approximation (iSOSIA). *JGR: Earth Surface* 116, F02012. https://doi.org/10.1029/2010JF001900
- Egholm DL, Pedersen VK, Knudsen MF, Larsen NK (2012) Coupling the flow of ice, water, and sediment in a glacial landscape evolution model. *Geomorphology* 141–142, 47–66.
- Pedersen VK, Egholm DL (2013) Glaciations in response to climate variations preconditioned by evolving topography. *Nature* 493, 206–210.
- Rowan AV, Egholm DL, Quincey DJ, Glasser NF (2015) Modelling the feedbacks between mass balance, ice flow and debris transport to predict the response to climate change of debris-covered glaciers in the Himalaya. *EPSL* 430, 427–438.
- Scherler D, Egholm DL (2020) Production and transport of supraglacial debris: insights from cosmogenic ¹⁰Be and numerical modeling, Chhota Shigri Glacier, Indian Himalaya. *JGR: Earth Surface* 125.
- Nagra report NAB 22-17 (background to spm and particle tracking): https://nagra.ch/downloads/arbeitsbericht-nab-22-17/

## 14. Coming from the MATLAB mfiles

| MATLAB (spm-3.5.3 `mfiles/`) | Python (`spmpy`) |
|---|---|
| `SPM = setup(L,H,nx,ny);` | `SPM = setup(L, H, nx, ny)` |
| `SPM = massbalance(SPM,fg,precipfactor);` | `SPM = massbalance(SPM, fg, precipfactor)` |
| `write(SPM);` | `write(SPM, case_dir)` |
| `SPM = SPMload;` | `SPM = load_spm()` |
| `fnr = N; loaddata;` | `d = load_output(N)`, then `d.bed`, `d.ice` ... |
| `fnr = N; loadparticles;` | `p = load_particles(N)`, then `p.xp`, `p.N10` ... |
| `load('output/tseries.dat')` | `load_tseries()` |
| `status` | `status()` or `python -m spmpy status` |
| `show(...)` | `show(...)`, same options |
| `movieframe(1:50,'showsliding',1)` | `movieframe(range(1, 51), showsliding=1)` |
| `hypsometry`, `flowlines`, `addflowlines`, `showflines`, `parhist`, `moraine`, `makecmap`, `interpcol`, `makenodelist` | same names |
| `test_sim/check_result` | `python test_sim/check_result.py` or `python -m spmpy check test_sim` |
| `linspace`, `meshgrid`, `scatteredInterpolant`, `interp2`, `inpolygon` | `linspace`, `meshgrid`, `scattered_interpolant`, `interp2_linear`, `inpolygon` from `spmpy` |

Differences to know:

- **Indices start at 0** in Python: `A(i,j)` is `A[i-1, j-1]`. The 1-based cell numbers in `nodelist.mat` (`nnx`, `nny`) are kept 1-based, as spm and the MATLAB tools expect.
- **Folders.** The MATLAB tools work in the current folder. The Python ones do too, and each also takes `case_dir`.
- **`write` doesn't change your `SPM`.** As in MATLAB, `write` resets `data.phi`, `Ka`, `Kq` and `Cs` from `hprop.sc` and `iprop.Ka`, `Kq`, `Cs` before writing them; the reset grids go into `SPM.mat`, and the `SPM` in your template is left as it was.
- **`SPM.mat`** holds only `SPM`. MATLAB's `write.m` saved its whole workspace (`SPM`, `fid` and so on) there.
- **How exact the inputs are.** From the same `SPM`, `write` gives the same bytes as `write.m` (checked against Octave running `write.m` on test_sim and on a case with every switch on, periglacial tables, cell data, a 7-point temperature series and values that test the integer rounding). `setup`, `linspace` and `massbalance` give the same numbers as Octave with `set_compat("octave")`. In the default MATLAB mode they follow MATLAB's rounding; in an earlier check against MATLAB-written inputs, 8 of the 200 melt values in `Mrate_T` still differed by 1 in the last bit (4 × 10⁻¹⁶ m/yr), probably because MATLAB's `sin` rounds differently. The one exception is `scattered_interpolant`: it uses the same triangles and arithmetic as Octave's `griddata`, but can pick a different first corner of a triangle, so interpolated values can differ in the last bits (test_sim: 1,028 of 3,200 bed cells, by at most 4 × 10⁻¹² m). MATLAB and Octave differ from each other by about as much there.
- **Plots** are matplotlib figures, not MATLAB figures. They show the same data with the same colours, but the 3-D lighting is approximated.
