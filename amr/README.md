# PLUTO-Chombo (AMR) build

How to build this solar wind model with adaptive mesh refinement (Chombo),
following chapter 13 of the PLUTO 4.4 User's Guide (`userguide.pdf`).
Everything is done by [`build_amr.sh`](build_amr.sh); this file explains what it does and why.

## Quick start (Ubuntu 22.04 / WSL)

```
amr/build_amr.sh            # deps + hdf5 + chombo + pluto
```

or step by step: `amr/build_amr.sh deps|hdf5|chombo|pluto`. Each step skips work that is
already done. Libraries go to `$AMR_HOME` (default `~/amr`), the executable to `build/amr/pluto`.

Useful variables: `JOBS` (make jobs), `AMR_HOME`, `PLUTO_TARBALL`, `CHOMBO_COMMIT`.

## What gets built

| Component | Version / source | Notes |
|---|---|---|
| HDF5 | 1.8.13, parallel (`CC=mpicc --enable-parallel`), static | Guide recommends < 1.8.14. Patched: `MPI_LB`/`MPI_UB` (removed in MPI-3, OpenMPI 4) replaced with `MPI_Type_create_hindexed` + `MPI_Type_create_resized` in `src/H5Smpio.c`. |
| Chombo | 3.2, `github.com/applied-numerical-algorithms-group-lbnl/Chombo_3.2` (commit pinned in the script) | The LBL SVN mentioned in the guide needs registration; the GitHub mirror is public. |
| PLUTO patch for Chombo | `Lib/chombo-3.2-patch.tar.gz` from `pluto-4.4-patch4.tar.gz` (plutocode.ph.unito.it) | Unpacked over the Chombo tree, as in §13.1.2. Only this file is taken from the distribution; PLUTO sources are this repository's `Src/`. The patch and `Src/Chombo/Patch{Euler,CTU}.cpp` call `FluxBox::resize()`, which is commented out (declaration and definition) in the GitHub Chombo_3.2; the script uncomments it in `lib/src/BoxTools/FluxBox.{H,cpp}`. |
| Chombo config | `DIM=3 MPI=TRUE OPT=TRUE DEBUG=FALSE`, g++/gfortran, mpicxx | Written to `lib/mk/Make.defs.local`. |
| PLUTO-Chombo | `Src/Templates/makefile.chombo` of this repo | `make.vars` from `make DIM=3 MPI=TRUE ... vars` in Chombo (what `setup.py --with-chombo: MPI=TRUE` does). Extra objects for our `definitions.h` (MHD, IDEAL, LINEAR): `plm_states.o vec_pot_diff.o PatchEuler.o update_stage.o`, plus `MHD/` and `EOS/Ideal/` makefiles. `local_make` adds the repo root to `VPATH`/includes (for `init.c`, `definitions.h`, `solarwind-src/`) and `-lnetcdf`. |

System packages: `build-essential gfortran csh perl git curl zlib1g-dev openmpi-bin libopenmpi-dev libnetcdf-dev python3-h5py`
(`csh` is needed by the link rule of `makefile.chombo`).

Time stepping: PLUTO-Chombo (`PatchPluto::advanceStep`, `PatchEuler.cpp`) works only with
`TIME_STEPPING RK2`; with `EULER` it stops with "works only with RK2" / `m_dptr != nullptr`.
The script therefore builds from `build/amr/definitions.h`, a copy of the root
`definitions.h` with `RK2` (the root file and the static build are untouched).

## Refinement criterion

By default (`AMR_TAGGING=solarwind` in `build_amr.sh`) the build defines `SOLARWIND_TAGGING`,
and `Src/Chombo/TagCells.cpp` uses [`solarwind-src/amr-tagging.h`](../solarwind-src/amr-tagging.h)
instead of PLUTO's default (Löhner's normalized 2nd derivative of the total energy):

* **shocks / compression fronts**: `C = −div(v)·Δr/|v|` (relative velocity jump per radial
  zone, level independent for a discontinuity); refined where `C ≥ Refine_thresh` (0.05).
  Refinement on `div v < 0` around the CME-driven shock was the best of the criteria compared
  in Icarus (Baratashvili et al. 2022, A&A, arXiv:2211.12867);
* **heliospheric current sheet**: zones where `B_r` changes sign with a θ or φ neighbour are
  always refined (as in AWSoM, Oran et al. 2013, ApJ, arXiv:1307.4510).

Why: with the default criterion and `Refine_thresh 0.3` level 1 grew to 31 % of the domain at
t = 1 day and 53 % at t = 2 days of the CME test (the 1/r² profile and every stream boundary
have a large normalized curvature), the run became ~20× more expensive than the static one.
On the static CME run output the new criterion (with `Tag_buffer_size 2`) tags 1–1.5 % of the
domain in the ambient wind (current sheet only) and 2–5.5 % with the CME and stream interaction
regions. `AMR_TAGGING=lohner amr/build_amr.sh pluto` builds PLUTO's default criterion.

`AMR_TAG_REGION="PHI_MIN PHI_MAX RMIN"` restricts the refinement to grid longitudes
`PHI_MIN..PHI_MAX` (deg, Earth at 180) and `r > RMIN` (au). The spheromak CME runs of
October 2024 (2 levels in the sector between the CME and Earth) used

```
AMR_TAG_REGION="120 260 0.15" amr/build_amr.sh pluto
SPH_INI=spheromak.ini BND=bnd.nc amr/run_amr_forecast.sh ~/amr-sph/run results/amr-sph 8 64 0
python3 scripts/earth_series.py --earth-from-bnd bnd.nc earth.txt
python3 scripts/earth_series.py --earth earth.txt --bfield OUT.txt ~/amr-sph/run/out/data.*.hdf5
```

## Changes in the model code for AMR

`solarwind-src/utils.h: map_to_global_indexes()` mapped local cell indices to the
60×180 `bnd.nc` grid using the static MPI decomposition (`prank`, `NX2`, `NX3`).
With Chombo patches are placed arbitrarily and may be refined, so under `CH_SPACEDIM`
the bnd cell is computed from the cell-center coordinates (`grid->x[JDIR]`, `grid->x[KDIR]`).
On the base level this gives the same indices; the static build is unchanged.

Restart from a checkpoint (`-restart N`, used by `run_amr_forecast.sh` for the forecast and to
resume a crashed background) needed two fixes:

* `Src/Chombo/AMRLevelPluto.cpp: readCheckpointLevel()` defined `m_UNew`/`m_UOld` without
  ghost zones (unlike `regrid()`/`initialGrid()`). The first regrid after a restart calls
  `computeRefGradient()`, which reads one zone outside each box → segmentation fault.
  The data are now read into a temporary and copied into arrays with `m_numGhost` ghosts.
* `init.c: UserDefBoundary()` calls `read_bnds()` (it does nothing if the data are loaded):
  on restart `Init()` is not called on every rank, so `bnd.nc` was not read there.

## Grid constraints

* `Block_factor` must divide the base grid sizes. With 60×180 cells in θ×φ use 4 (not 8).
* `Ref_ratio` needs `Levels+1` numbers, `Regrid_interval` needs `Levels`.
* The inner-boundary data (`bnd.nc`) is 60×180, refined boundary cells take the value
  of the bnd cell they lie in.

## Running

Smoke test (needs `bnds/bnd.nc`, see `scripts/download_bnds.py --prepare`):

```
amr/run_amr_test.sh [run_dir] [ranks] [steps]     # default ~/amr/run-test 4 20
```

It copies the executable, `amr/pluto_amr_test.ini` and `bnds/bnd.nc` into the run dir,
runs `mpirun -n 4 ./pluto -i pluto_amr_test.ini -maxsteps 20` and prints the levels of the
last plot file with [`check_hdf5.py`](check_hdf5.py) (needs `python3-h5py`).
Expected with `AMR_TAGGING=lohner` (verified 2026-11-11, WSL, 4 ranks, ~10 s, ~300 MB; with the
default shock + current-sheet criterion there is nothing to refine in the first steps of an
SWPC boundary — no shock yet, and `B1` has one sign — so the file has level 0 only):

```
coarse step:  19;  t = 9.500000e-03;  dt = 5.000000e-04;
out/data.0002.hdf5 time 0.01 levels 2
level 0: 24 boxes, 691200 cells, finite=True, rho [1.5, 382], vr [0.257, 0.304] au/day
level 1: 51 boxes, 227520 cells, finite=True, rho [72.1, 394], vr [0.244, 0.312] au/day
```

`pluto_amr_test.ini`: X1 = 64 cells (0.1–1.7 au), 1 refinement level (ratio 2, threshold 0.3),
plot file every 10 coarse steps, no checkpoints.

Output is HDF5 (`out/data.NNNN.hdf5`), controlled by `[Chombo HDF5 output]`;
the `[Static Grid Output]` dbl/vtk settings are ignored by PLUTO-Chombo.
Per-rank logs are `out/pout.N`.

## Images and video (image-gen)

image-gen reads static-grid `.dbl` files, so the HDF5 plot files are converted first:

```
python3 amr/hdf5_to_dbl.py RUN/out RUN/dbl [--level L] [--numbering time|index]
amr/render_amr.sh RUN_DIR IMAGES_DIR [level] [numbering] [ru|en]   # convert + image-gen + ffmpeg
```

* [`hdf5_to_dbl.py`](hdf5_to_dbl.py) writes `data.NNNN.dbl` (8 variables
  `rho vx1 vx2 vx3 Bx1 Bx2 Bx3 prs`, float64, i fastest — the same layout as PLUTO's
  `single_file` dbl). The levels are composited onto the uniform grid of `--level`:
  coarser data is repeated into the finer cells, finer levels up to `--level` overwrite it.
  `--level 0` (default) gives the base grid; Chombo has already averaged the finer levels
  down onto it. `--level 1` is 2× finer in every direction (8× the data:
  ~2.8 GB per file for the 512×60×180 production grid).
* Numbering: image-gen draws `data.0010`..`data.0131` as hourly frames. `--numbering time`
  (default) gives `N = 10 + round((t − 10)·24)`, as `pluto.ini` writes the static files
  (`--n0 --t0 --dt` change this). Files whose time is not on that grid are skipped.
  `--numbering index` numbers the files 10, 11, … in time order (tests).
* The script prints the grid to use in image-gen's `[dimensions]`; `render_amr.sh` writes
  the image-gen settings (`RUN_DIR/image-gen-settings-L<level>.ini`) from it, takes the start
  date from `bnds/bnd.nc` and makes a video when there are ≥ 15 frames.

## Full forecast with AMR

```
amr/run_amr_forecast.sh RUN_DIR RESULTS_DIR [ranks] [nx1] [level]   # e.g. ~/amr/full results/20261106 8 64 0
```

Same scheme as `scripts/run_forecast.py --mode const`, on `bnds/bnd.nc`
(or `BND=path/to/bnd.nc amr/run_amr_forecast.sh ...`, e.g. a CME run from
`bnds/archive/swpc_wsaenlil_cme/`):

1. background t = 0..10 with [`pluto_b_amr.ini`](pluto_b_amr.ini): output to `out-b/`,
   plot and checkpoint files every model day;
2. forecast with [`pluto_amr.ini`](pluto_amr.ini): `-restart N` from the last checkpoint
   `out-b/chk.NNNN.hdf5` (copied to `out/`), `tstop 15.02`, a plot file every 1/24 day;
3. `render_amr.sh` with `--numbering time`: frames 10..130 → `RESULTS_DIR/amr` and `amr-en`
   (PNG, `chart*.txt`, `video.mp4`).

The ini files are the test grid of `pluto_amr_test.ini` (1 refinement level); `nx1` replaces
the base X1 cells (512 = production). Why the background goes to `out-b/` and `tstop` is 15.02:
the run ends up to one CFL step before `tstop` (see Known quirks), so the background ends just
before t = 10 and the forecast writes its first plot file when it crosses t = 10
(the background's last plot file would otherwise take frame 10), and 15.02 makes sure the
crossing of t = 15 (frame 130) is reached.
Plot files are written at the first step after each hour, so their time is up to one step
(5·10⁻⁴ day) after the frame time; the converter accepts up to 1/4 of a frame.

Quick CME test (the background is reused if `RUN_DIR/background.done` exists):

```
FORECAST_DAYS=2 BND=bnds/archive/swpc_wsaenlil_cme/20260603_1309/bnd.nc \
    amr/run_amr_forecast.sh ~/amr/cme2 results/20260603 16 64 0
```

The forecast writes a checkpoint every 0.25 day (`out/chk.NNNN.hdf5`); rerunning the same
command after a crash continues from the latest one. Frames that are already computed can be
drawn at any time with `amr/render_amr.sh RUN_DIR IMAGES_DIR 0 time`.

CME of 2026-06-03 (X1 = 64, 1 level, shock + HCS criterion), speed at Earth, km/s, hours after
the start of the forecast, static run vs AMR:

| h | 26 | 27 | 28 | 29 | 30 | 32 | 34 | 36 |
|---|---|---|---|---|---|---|---|---|
| static | 432 | 475 | 583 | 724 | 825 | 951 | 1024 | 1029 |
| AMR | 425 | 464 | 604 | 772 | 837 | 929 | 979 | 1023 |

The arrival time is the same; with AMR the shock is steeper (the jump takes ~2 h instead of ~3 h)
and the density peak is higher (44.5 vs 40.3 cm⁻³·au²). Over the 49 hourly frames of the 2-day
test the speed at Earth differs by 11 km/s on average (max 72 km/s, in the shock); the maximum is
1087 km/s at h39 with AMR vs 1035 km/s at h35 static. The 2-day forecast took ~40 min of
computing on 16 ranks (+ 30 s for images and video).

Cost with the fixed `dt = 5e-4` (`CFL_max_var 1.0`, 30 000 coarse steps for 15 days):
X1 = 64, 1 level, 16 ranks (CME of 2026-06-03): default criterion ≈ 1.5–2.2 s per step and growing
(stopped); shock + HCS criterion: background 2 h 55 min (0.3–0.8 s per step), forecast ≈ 0.6–0.7 s
per step (≈ 45 min for 2 days, ≈ 2 h for 5 days). The static build: ≈ 0.15 s per step on 8 ranks.

Checked (2026-11-11) on the smoke test output:
* layout: the converted AMR file at t = 0 matches a static run on the same grid
  (`vx1` to 1e-16). `rho`, `Bx1`, `prs` differ by up to 1.6 % in the first radial cells
  because the static build starts from a slightly different initial profile near the
  inner boundary (the AMR one is exactly ∝ 1/r² at the cell centres), not because of the conversion;
* `render_amr.sh ~/amr/run-test IMG 0 index` and `... 1 index` give 3 frames each
  (64×60×180 and 128×120×360 grids). `-restart N` needs a checkpoint file (`Checkpoint_interval`).

### Known quirks

* With `CFL_max_var 1.0` the time step cannot grow, so it stays at `first_dt`
  (5e-4 here). Raise `CFL_max_var` (e.g. 1.1) or `first_dt` for long runs.
* Chombo's `AMR::run` stops when `t + dt_cfl > tstop`, where `dt_cfl` is the unlimited
  CFL step. With a short `tstop` (e.g. 0.02) the run ends after a couple of steps.
  Use a large `tstop` with `-maxsteps`, or keep `tstop` much larger than `dt_cfl`.
  This also matters for the production scheme (`pluto_b.ini`, then `-restart 10`).
* RK2 is a different time integrator than the static EULER build, so results are not
  bit-comparable to the static runs.

## WSL notes

WSL is killed when Windows runs out of commit memory (no page file and a large
application running). Enable a page file (System Properties → Advanced →
Performance → Virtual memory: system managed, or 8–16 GB on C:) or build with a small `JOBS`.
Run scripts from PowerShell (`wsl.exe -e bash script.sh`): Git Bash rewrites `/mnt/...` paths.
Keep run directories short (e.g. `~/amr/run-test`): long `output_dir` paths get truncated.
