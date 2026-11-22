# Solar wind MHD simulator

Based on [PLUTO](https://plutocode.ph.unito.it/) 4.4-patch1.

## Authors (of the part that is not original PLUTO code)

* Samvel Arutyunyan (boundary conditions)
* Alexander Kodukov (parallelization)
* Dmitry Pavlov (initial and boundary conditions)
* Maksim Subbotin (parallelization, scripting)

## Build

### Prerequisites

* An MPI implementation
* `gcc`
* `make`
* `libnetcdf-dev`

### Build

```
make
```
## Run

### Getting boundary conditions

`scripts/download_bnds.py` downloads WSA-Enlil `bnd.nc` files from the
[NCEI Space Weather Portal](https://www.ncei.noaa.gov/cloud-access/space-weather-portal/download?sat=SWPC-Models&inst=ENLIL&products=swpc_wsaenlil_bkg,swpc_wsaenlil_cme)
archive (products `swpc_wsaenlil_bkg` and `swpc_wsaenlil_cme`) into
`bnds/archive/<product>/<YYYYMMDD_HHMM>/bnd.nc`. Only Python 3 standard library is needed.

```
python3 scripts/download_bnds.py --start 2026-10-27 --end 2026-11-06 --prepare 2026-11-06
```

`--prepare DATE` copies the background bnd of `DATE` to `bnds/bnd.nc` and of the
previous 10 days to `bnds/bnd-1.nc`..`bnds/bnd-10.nc` (see `--days`).

### Full pipeline: PLUTO, images, video

`scripts/run_forecast.py` runs PLUTO in the stationary background mode (`const`;
`--mode daily` or `--mode both` for the evolving one) for one date from
`bnds/archive`, then `image-gen` (ru and en) and `ffmpeg`:

```
python3 scripts/run_forecast.py --date 20261106 --np 32
```

Results go to `results/<date>/{const,const-en,daily,daily-en}/` (PNG frames,
`chart.txt`, `chart-stereo-a.txt`, `video.mp4`); PLUTO run directories to `runs/<date>/`.
For a quick test use a coarse radial grid: `--nx1 64 --no-vtk`.

With CMEs: `--bnd bnds/archive/swpc_wsaenlil_cme/<YYYYMMDD_HHMM>/bnd.nc` takes the main
`bnd.nc` from a CME run. Such a file (`program cone2bc`) has several time frames (`TIME`,
seconds from `obsdate`); the frames with CME cones are inserted at the inner boundary at
model time `10 + TIME/86400` days, the rest is the ambient frame. The `boundary LVV=...`
attribute is a fixed template; the CME itself shows as `V1` above the 700 km/s ambient cap.
Example (CME of 2026-06-03, up to 1480 km/s, ~15° from the Sun–Earth line):

```
python3 scripts/run_forecast.py --date 20260603 --nx1 64 --no-vtk \
    --bnd bnds/archive/swpc_wsaenlil_cme/20260603_1309/bnd.nc
```
Requires `image-gen` built in `image-gen/build` (see `image-gen/README.md`), `ffmpeg`,
`python3-netCDF4` and the PT Sans font installed.

### Stationary background mode

1. Place a `bnd.nc` file in the `bnd` directory.

2. Run a simulation from 10 days before the starting date to the starting date:

```
mpirun -n 32 ./pluto -i pluto_b.ini
```

3. Run a simulation from the starting date for 5 days:

```
mpirun -n 32 ./pluto -i pluto.ini -restart 10
```

### Evolving background mode

1. Place a `bnd.nc` file, and also `bnd-1.nc`..`bnd-10.nc` in the `bnd` directory.

2. Run a simulation from 10 days before the starting date to the starting date:

```
mpirun -n 32 ./pluto -i pluto_b_daily.ini
```

3. Run a simulation from the starting date for 5 days:

```
mpirun -n 32 ./pluto -i pluto.ini -restart 10
```

### Spheromak CME (magnetic flux rope)

`solarwind-src/spheromak.h` inserts a linear force-free spheromak (as in EUHFORIA,
Verbeke et al. 2019) through the inner boundary instead of the hydrodynamic cone. It is
enabled by a `spheromak.ini` file in the run directory (`key value` lines: `t0` in hours
from `obsdate` of `bnd.nc`, `lat`, `lon` (HEEQ, deg), `v` (km/s), `radius` (au) or
`halfwidth` (deg), `rho` (kg/m³), `T` (K), `flux` (Wb), `tilt` (deg), `helicity` (±1); see the
header of `spheromak.h`). While it is enabled the CME frames of `bnd.nc` are ignored.

```
scripts/run_bkg.sh bnds/archive/swpc_wsaenlil_cme/20241009_0424/bnd.nc ~/runs/oct-bkg 8   # 10-day spin-up
scripts/run_sph.sh ~/runs/oct-bkg ~/runs/oct-sph results/oct-sph.txt 8 \
    lat 8 lon 20 halfwidth 45 v 500 flux 1.2e14 rho 3e-18 tilt 90 helicity -1
python3 scripts/sph_analyze.py OMNI.csv results/oct-sph.txt     # arrival, v max, Bz vs OMNI
```

`run_bkg.sh` uses the repository ini files with 64 radial cells (`NX1=...`, or `TEMPLATE=dir`);
`run_sph.sh` restarts the forecast from day 10 and writes the solar wind at Earth (hour,
n·r², v, B_r, B_θ, B_φ in nT; B_z ≈ −B_θ) with `scripts/earth_series.py`. Other tools:
`sph_grid.sh` (parameter scan), `sph_axis.py` (rotation of the flux-rope axis),
`bnd_shift.py` (shift of the ambient speed at the inner boundary).

### Adaptive mesh refinement (PLUTO-Chombo)

See [`amr/README.md`](amr/README.md): `amr/build_amr.sh` builds HDF5, Chombo 3.2 and
PLUTO-Chombo from scratch; `amr/run_amr_forecast.sh` runs the background and the forecast
(`SPH_INI=spheromak.ini` for a spheromak CME). The refinement criterion (shocks and the
heliospheric current sheet) is in `solarwind-src/amr-tagging.h`.

### Own background from ADAPT magnetograms

Instead of the SWPC WSA background, `bnd.nc` can be computed from an ADAPT-GONG map
(12 realizations) with the [inner-boundary](https://github.com/Entroforce/inner-boundary)
chain, checked out next to this repository (`../inner-boundary`):
ADAPT → POT3D (PFSS 1–2.5 R☉ + PFCS 2.5–21.5 R☉) → field-line tracing → WSA speed → `bnd.nc`.

Setup (Ubuntu 22.04 / WSL):

```
git clone https://github.com/Entroforce/inner-boundary ../inner-boundary
git clone https://github.com/Entroforce/POT3D ../inner-boundary/POT3D
sudo apt install gfortran libhdf5-dev openmpi-bin libopenmpi-dev
pip install numpy scipy astropy sunpy pfsspy "streamtracer>=2" h5py fits2hdf netCDF4 matplotlib
```

Build POT3D (→ `POT3D/bin/pot3d`; the example uses the serial HDF5 of `libhdf5-dev`):

```
cd ../inner-boundary/POT3D
cp build_examples/build_cpu_mpi-only_gcc10+11_ubuntu20.04.sh my_build.sh && ./my_build.sh
```

```
cd ../inner-boundary && ./run_adapt.sh adapt40311_..._20241009040000_....fts.gz 0 ~/corona/20241009 8
python3 scripts/merge_cme_bnd.py SWPC_CME_bnd.nc ~/corona/20241009/r00/bnd.nc bnd_cme.nc   # SWPC cone on top
scripts/ens_corona.sh ADAPT.fts.gz SWPC_CME_bnd.nc ~/corona/ens 0 11                        # all realizations
```

ADAPT maps: `https://gong.nso.edu/adapt/maps/gong/<year>/`. `scripts/ens_run.sh`,
`ens_bkg_check.py` run and score the ensemble; `wsa_calibrate.py`, `wsa_fit.py`,
`wsa_diag.py` check the WSA speed against OMNI with ballistic mapping. As in the SWPC files,
`B1` is a constant +500 nT and the polarity is only in `BP`; the model does not use `BP`
yet, so there is no heliospheric current sheet in the boundary data.

Python packages for the scripts: `numpy`, `netCDF4`, `matplotlib`, `astropy`, `sunpy`,
`h5py` (HDF5 output of PLUTO-Chombo).

## Results

Enjoy `dbl` files (internal format of PLUTO) and `vtk` files (openable in Paraview).

`data.0010.dbl` and `data.0010.vtk` are initial conditions. After
number 10, a file is saved every 1 hour of simulation, so
`data.0130.dbl` and `data.0130.vtk` are 5 days after the starting date.

The coordinate system is HEEQ.

## Papers

S. Arutyunyan, A. Kodukov, M. Subbotin, D. Pavlov. MHD Forecasting of Solar Wind With Coronal Mass Ejections. Space Weather **23**(12), e2025SW004403 (2025). DOI [10.1029/2025SW004403](https://doi.org/10.1029/2025SW004403) (open access). 

S. Arutyunyan, A. Kodukov, M. Subbotin, D. Pavlov. A Prototype of a Background Solar Wind Forecasting Service Based on MHD Modeling and WSA Boundary Conditions. Cosmic Research **61**, pp. 457–463 (2023). DOI: [10.1134/S0010952523700508](https://doi.org/10.1134/S0010952523700508).
