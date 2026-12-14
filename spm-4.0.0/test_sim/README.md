# test_sim: test simulation for spm-4.0.0

A synthetic river landscape (`synthetic_fluvial.mat`) on a 40 × 20 km grid with 500 m cells (80 × 40), glaciated for 1,000 years with a constant sea-level temperature of 7 °C, Schoof sliding, quarrying and abrasion. Everything else uses the `setup` defaults. Use it to check that your build of spm works.

## Run it

From the `spm-4.0.0` folder, after building spm (see the main README):

```
./spm test_sim
```

It takes about 13 s on one core and 4 s on four. spm writes `output/output0.dat` to `output10.dat` (every 100 years) and `output/tseries.dat`.

`input/` holds the inputs for this set-up (written in spm-3.5.3 by Octave from the MATLAB version of this template), so you don't need Python to run the test. To write them yourself, run `python template.py` (it finds `../pyfiles` if `spmpy` isn't installed). It writes the same files except `meshdata.input`, where 1,028 of the 3,200 bed elevations differ by at most 4 × 10⁻¹² m (the interpolation of the scattered topography; see the user guide, section 14). The run is the same to well within the 1% check: mean ice thickness 26.655 m in both.

## Check the result

In this folder:

```
python check_result.py
```

(or `python -m spmpy check test_sim` from `spm-4.0.0`).

It compares the mean ice thickness at the end of the run with the reference run in `expected/tseries.dat`, and says OK if they agree within 1%.

Reference values at 1,000 yr (`output10.dat`), from spm-3.5.3 built with gcc 13.3 on Linux, 1 and 4 threads (spm-4.0.0 runs the same C code and gives the same values):

| Quantity | Value |
|---|---|
| Mean ice thickness over the domain (tseries column 3, at 990 yr) | 26.66 m |
| Ice volume | 21.3 km³ |
| Glacier area (ice > 10 m) | 231 km² |
| Maximum ice thickness | 423 m |
| Maximum cumulative quarrying / abrasion | 98 m / 97 m |

Different compilers, flags or numbers of threads can change the last digits. A difference of more than 1% means something is wrong.

## Files

- `template.py`: the setup for this run.
- `synthetic_fluvial.mat`: the topography (`xt`, `yt`, `zt`) the template interpolates onto the grid.
- `input/`: the input files for this set-up (see above).
- `output/`: empty; spm writes the results here.
- `expected/tseries.dat`: the time series of the reference run.
- `check_result.py`: compares your run with the reference.
