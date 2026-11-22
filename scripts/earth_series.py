#!/usr/bin/env python3
"""Solar wind at Earth from PLUTO output, without image-gen and without keeping the files.

Reads static-grid .dbl files (any radial size) or PLUTO-Chombo HDF5 plot files and
interpolates n*r^2 and |v| (km/s) at the Earth position of every hourly frame,
the same quantities as image-gen's chart.txt ("hour  n*r^2  v").
For HDF5 the finest AMR level that covers the 8 interpolation cells is used
(Chombo plot files keep every level, so the result has the full AMR resolution).

Earth positions (r, colatitude, longitude in the model grid, one line per frame)
come from an image-gen log: image-gen prints "EARTH: ..." for the frame after
every "chart for ..." line (run it with cores=1 so the lines are in order).

  --scheme imagegen  place the value of cell i at x0 + i*dx, as image-gen does
                     (reproduces chart.txt; biased by half a cell)
  --scheme center    cell centres x0 + (i + 0.5)*dx (default, use to compare grids)

Usage:
  python3 scripts/earth_series.py --earth earth.txt OUT.txt FILES... [--frame-from-time]
  python3 scripts/earth_series.py --make-earth image-gen.log earth.txt
  python3 scripts/earth_series.py --earth-from-bnd bnds/bnd.nc earth.txt   (sunpy, no image-gen)
FILES are data.NNNN.dbl (needs --nx1/--nx2/--nx3, default 512 60 180) or data.NNNN.hdf5.
The hour is N - 10 for data.NNNN.dbl (or round((t - 10)*24) with --dbl-out out/dbl.out, for a
forecast restarted before t = 10 days), round((t - 10)*24) for HDF5. Rows already in
OUT.txt are kept, so the script can be called repeatedly on new files (--delete
removes each file after reading, except frames listed in --keep).
"""
import argparse
import math
import os
import re
import sys

import numpy as np

AU_KM = 149597870.7
DAY_S = 86400.0
R0, R1 = 0.1, 1.7
TH0, TH1 = math.pi / 6, 5 * math.pi / 6
PH0, PH1 = 0.0, 2 * math.pi
VARS = 8  # rho vx1 vx2 vx3 Bx1 Bx2 Bx3 prs
# code units of B -> nT: B[G] = B_code * sqrt(4 pi rho_unit) * v_unit, 1 G = 1e5 nT
B_NT = math.sqrt(4 * math.pi * 1.67262171e-24) * (1.495978707e13 / 86400.0) * 1e5


def make_earth(log, out):
    lines = open(log, errors="replace").read().splitlines()
    pos = []
    for i, line in enumerate(lines):
        m = re.match(r"EARTH: r=(\S+), colat=(\S+), long=(\S+)", line)
        if m:
            pos.append(tuple(float(x) for x in m.groups()))
    # the line after "chart for frame N" is the position of frame N+1; extrapolate frame 0
    first = tuple(2 * a - b for a, b in zip(pos[0], pos[1]))
    pos = [first] + pos[:-1]
    with open(out, "w") as f:
        for h, p in enumerate(pos):
            f.write(f"{h} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
    print(f"{len(pos)} positions -> {out}")


def earth_from_bnd(bnd, out, hours=121):
    """Earth positions without image-gen: hour 0 is obsdate_cal of bnd.nc (model t = 10 days,
    frame 10), Earth at HEEQ longitude 0 = grid longitude pi, colatitude = 90 deg - B0
    (heliographic latitude of Earth, sunpy)."""
    import datetime as dt
    from astropy.time import Time
    from netCDF4 import Dataset
    from sunpy.coordinates import get_earth
    with Dataset(bnd) as f:
        t0 = dt.datetime.strptime(f.getncattr("obsdate_cal")[:13], "%Y-%m-%dT%H")
    e = get_earth(Time([t0 + dt.timedelta(hours=h) for h in range(hours)]))
    with open(out, "w") as f:
        for h in range(hours):
            f.write(f"{h} {e.radius.au[h]:.6f} {math.pi / 2 - e.lat.rad[h]:.6f} {math.pi:.6f}\n")
    print(f"{hours} positions from {t0:%Y-%m-%d %H} UT -> {out}")


def weights(x, x0, dx, n, scheme):
    """lower index, upper index (clamped), and weight of the upper one along one axis."""
    s = (x - x0) / dx - (0.5 if scheme == "center" else 0.0)
    i = int(math.floor(s))
    w = s - i
    return i, i + 1, w


def interp(get, point, dims, scheme):
    r, th, ph = point
    nx1, nx2, nx3 = dims
    i, i1, wi = weights(r, R0, (R1 - R0) / nx1, nx1, scheme)
    j, j1, wj = weights(th, TH0, (TH1 - TH0) / nx2, nx2, scheme)
    k, k1, wk = weights(ph, PH0, (PH1 - PH0) / nx3, nx3, scheme)
    if scheme == "imagegen":  # image-gen clamps the upper index at the edges
        i1 = min(i1, nx1 - 1); j1 = min(j1, nx2 - 1)
    rho = vel = 0.0
    bsum = [0.0, 0.0, 0.0]
    for a, wa in ((i, 1 - wi), (i1, wi)):
        rc = R0 + (a + 0.5) * (R1 - R0) / nx1
        for b, wb in ((j, 1 - wj), (j1, wj)):
            for c, wc in ((k, 1 - wk), (k1, wk)):
                w = wa * wb * wc
                v = get(a, b, c % nx3)
                rho += w * v[0] * rc * rc
                vel += w * math.sqrt(v[1] ** 2 + v[2] ** 2 + v[3] ** 2) * AU_KM / DAY_S
                for m in range(3):
                    bsum[m] += w * v[4 + m] * B_NT
    return rho, vel, bsum


def from_dbl(path, point, dims, scheme):
    nx1, nx2, nx3 = dims
    n = nx1 * nx2 * nx3
    if os.path.getsize(path) % (n * 8) or os.path.getsize(path) // (n * 8) < VARS:  # 8 vars, 9 with GLM psi
        raise ValueError(f"{path}: size does not match {nx1}x{nx2}x{nx3}")
    mm = np.memmap(path, dtype="<f8", mode="r")

    def get(i, j, k):
        idx = i + nx1 * (j + nx2 * k)
        return [mm[v * n + idx] for v in range(7)]

    return interp(get, point, dims, scheme), None


def from_hdf5(path, point, scheme):
    import h5py

    with h5py.File(path, "r") as f:
        t = float(f.attrs["time"])
        nlev = int(f.attrs["num_levels"])
        for lev in reversed(range(nlev)):
            g = f[f"level_{lev}"]
            dom = g.attrs["prob_domain"]
            dims = (dom[3] + 1, dom[4] + 1, dom[5] + 1)
            boxes = [(tuple(int(x) for x in b), int(o)) for b, o in zip(g["boxes"][:], g["data:offsets=0"][:])]
            data = g["data:datatype=0"]

            def find(i, j, k):
                for (ilo, jlo, klo, ihi, jhi, khi), off in boxes:
                    if ilo <= i <= ihi and jlo <= j <= jhi and klo <= k <= khi:
                        ni, nj, nk = ihi - ilo + 1, jhi - jlo + 1, khi - klo + 1
                        idx = (i - ilo) + ni * ((j - jlo) + nj * (k - klo))
                        m = ni * nj * nk
                        return [float(data[off + v * m + idx]) for v in range(7)]
                return None

            cache = {}

            def get(i, j, k):
                if (i, j, k) not in cache:
                    cache[(i, j, k)] = find(i, j, k)
                if cache[(i, j, k)] is None:
                    raise KeyError
                return cache[(i, j, k)]

            try:
                return interp(get, point, dims, scheme), (t, lev)
            except KeyError:
                continue
    raise ValueError(f"{path}: Earth point not covered")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--make-earth", nargs=2, metavar=("LOG", "OUT"))
    ap.add_argument("--earth-from-bnd", nargs=2, metavar=("BND", "OUT"),
                    help="Earth positions for the forecast hours of BND.nc (sunpy), no image-gen")
    ap.add_argument("--earth", help="earth positions file (hour r colat lon)")
    ap.add_argument("--scheme", choices=("center", "imagegen"), default="center")
    ap.add_argument("--nx1", type=int, default=512)
    ap.add_argument("--nx2", type=int, default=60)
    ap.add_argument("--nx3", type=int, default=180)
    ap.add_argument("--bfield", action="store_true",
                    help="append B_r, B_theta, B_phi at Earth in nT (HEEQ; Bz_GSE ~ -B_theta)")
    ap.add_argument("--delete", action="store_true", help="delete each file after reading")
    ap.add_argument("--keep", default="", help="comma-separated hours whose files are not deleted")
    ap.add_argument("--dbl-out", help="dbl.out of the run: hour from the frame time, not N - 10; "
                    "frames before t = 10 days are skipped (and deleted with --delete)")
    ap.add_argument("out", nargs="?")
    ap.add_argument("files", nargs="*")
    args = ap.parse_args()

    if args.make_earth:
        return make_earth(*args.make_earth)
    if args.earth_from_bnd:
        return earth_from_bnd(*args.earth_from_bnd)
    if not args.earth or not args.out:
        sys.exit("need --earth and OUT")
    earth = {}
    for line in open(args.earth):
        h, r, th, ph = line.split()
        earth[int(h)] = (float(r), float(th), float(ph))
    rows = {}
    if os.path.exists(args.out):
        for line in open(args.out):
            p = line.split()
            rows[int(p[0])] = line.rstrip("\n")
    keep = {int(x) for x in args.keep.split(",") if x}
    tframe = {}
    if args.dbl_out:
        for line in open(args.dbl_out):
            p = line.split()
            if len(p) > 1:
                tframe[int(p[0])] = float(p[1])

    for path in args.files:
        base = os.path.basename(path)
        if path.endswith(".dbl"):
            n = int(re.search(r"data\.(\d+)\.dbl", base).group(1))
            x = (tframe[n] - 10.0) * 24 if args.dbl_out else n - 10
            h = int(round(x))
            if h not in earth or abs(x - h) > 0.25:
                if args.delete and args.dbl_out and h < 0:
                    os.remove(path)
                continue
            (rho, vel, b), _ = from_dbl(path, earth[h], (args.nx1, args.nx2, args.nx3), args.scheme)
            extra = f" {b[0]:.3f} {b[1]:.3f} {b[2]:.3f}" if args.bfield else ""
        else:
            import h5py
            with h5py.File(path, "r") as f:
                t = float(f.attrs["time"])
            x = (t - 10.0) * 24
            h = int(round(x))
            if abs(x - h) > 0.25 or h not in earth:
                print(f"skip {base}: t={t:.6g}")
                continue
            (rho, vel, b), (t, lev) = from_hdf5(path, earth[h], args.scheme)
            extra = f" {lev}" + (f" {b[0]:.3f} {b[1]:.3f} {b[2]:.3f}" if args.bfield else "")
        rows[h] = f"{h} {rho:.6e} {vel:.6e}{extra}"
        print(f"{base}: h{h} n*r^2={rho:.3f} v={vel:.1f}{extra}")
        if args.delete and h not in keep:
            os.remove(path)
    with open(args.out + ".tmp", "w") as f:
        for h in sorted(rows):
            f.write(rows[h] + "\n")
    os.replace(args.out + ".tmp", args.out)


if __name__ == "__main__":
    main()
