#!/usr/bin/env python3
"""Convert PLUTO-Chombo HDF5 plot files (out/data.NNNN.hdf5) to PLUTO static-grid
.dbl files (data.NNNN.dbl) that image-gen can read.

A .dbl file ("single_file" mode) holds every variable (rho vx1 vx2 vx3 Bx1 Bx2 Bx3 prs)
one after another as float64 on the uniform grid, i fastest, then j, then k.

The AMR levels are composited onto the uniform grid of level --level:
coarser levels are copied (piecewise constant) into the cells they cover, finer
levels overwrite them where they exist. Levels finer than --level are skipped:
Chombo averages them down onto the coarser levels, so the coarse data already
holds their (conservative) average.
  --level 0   base resolution (same size as the static run with the same ini)
  --level 1   resolution of level 1 (2x in every direction with Ref_ratio 2, 8x the data)

File numbers. image-gen takes data.0010 .. data.0131 and treats them as hourly
frames, as written by pluto.ini (t0 = 10 days, one file every 1/24 day). By default
the number comes from the plot time: N = n0 + round((time - t0) / dt) with
n0 = 10, t0 = 10, dt = 1/24 (files more than dt/4 off a frame time are skipped). --numbering index numbers the files n0, n0+1, ...
in time order instead (for tests).

The script prints the grid size to put into the [dimensions] section of the
image-gen settings (radius, latitude, longitude).

Usage: python3 amr/hdf5_to_dbl.py RUN/out OUT_DIR [--level L] [--numbering time|index]
"""
import argparse
import glob
import os
import sys

import h5py
import numpy as np

VARS = ["rho", "vx1", "vx2", "vx3", "Bx1", "Bx2", "Bx3", "prs"]


def level_boxes(f, lev):
    """(box, offset) for every box of a level; box = (ilo, jlo, klo, ihi, jhi, khi)."""
    g = f[f"level_{lev}"]
    boxes = g["boxes"][:]
    offsets = g["data:offsets=0"][:]
    return [(tuple(int(x) for x in b), int(o)) for b, o in zip(boxes, offsets)]


def composite(f, var_index, nvar, target, ratios):
    """3D array (k, j, i) of one variable on the grid of level `target`."""
    dom = f[f"level_{target}"].attrs["prob_domain"]
    shape = (dom[5] + 1, dom[4] + 1, dom[3] + 1)
    out = np.full(shape, np.nan)
    for lev in range(target + 1):
        r = int(np.prod(ratios[lev:target]))  # cells of `target` per cell of `lev`
        data = f[f"level_{lev}"]["data:datatype=0"]
        for (ilo, jlo, klo, ihi, jhi, khi), off in level_boxes(f, lev):
            ni, nj, nk = ihi - ilo + 1, jhi - jlo + 1, khi - klo + 1
            n = ni * nj * nk
            start = off + var_index * n
            block = data[start:start + n].reshape(nk, nj, ni)
            if r > 1:
                block = block.repeat(r, 0).repeat(r, 1).repeat(r, 2)
            out[klo * r:(khi + 1) * r, jlo * r:(jhi + 1) * r, ilo * r:(ihi + 1) * r] = block
    if np.isnan(out).any():
        raise ValueError(f"{f.filename}: level {target} composite has uncovered cells")
    return out


def convert(path, dst, level):
    with h5py.File(path, "r") as f:
        nvar = int(f.attrs["num_components"])
        names = [f.attrs[f"component_{i}"].decode() for i in range(nvar)]
        if names[:len(VARS)] != VARS:
            raise ValueError(f"{path}: components {names}, expected {VARS}")
        max_level = int(f.attrs["max_level"])
        if level > max_level:
            raise ValueError(f"{path}: --level {level} > max_level {max_level}")
        nlev = int(f.attrs["num_levels"])
        ratios = [int(f[f"level_{l}"].attrs["ref_ratio"]) for l in range(nlev)]
        # a level that does not exist yet (no refinement at this time) is still
        # written at its resolution, from the coarser levels
        while len(ratios) < level:
            ratios.append(ratios[-1] if ratios else 2)
        used = min(level, nlev - 1)
        tmp = dst + ".tmp"
        with open(tmp, "wb") as out:
            for v in range(len(VARS)):
                arr = composite(f, v, nvar, used, ratios)
                r = int(np.prod(ratios[used:level]))
                if r > 1:
                    arr = arr.repeat(r, 0).repeat(r, 1).repeat(r, 2)
                arr.astype("<f8").tofile(out)
        os.replace(tmp, dst)
        return float(f.attrs["time"]), arr.shape, nlev


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", help="directory with data.NNNN.hdf5 (or one .hdf5 file)")
    ap.add_argument("dst", help="output directory for data.NNNN.dbl")
    ap.add_argument("--level", type=int, default=0, help="resolution level of the output grid (default 0)")
    ap.add_argument("--numbering", choices=("time", "index"), default="time")
    ap.add_argument("--n0", type=int, default=10, help="number of the first frame (default 10)")
    ap.add_argument("--t0", type=float, default=10.0, help="time of frame n0, days (default 10)")
    ap.add_argument("--dt", type=float, default=1.0 / 24, help="time between frames, days (default 1/24)")
    args = ap.parse_args()

    files = [args.src] if args.src.endswith(".hdf5") else sorted(glob.glob(os.path.join(args.src, "data.*.hdf5")))
    if not files:
        sys.exit(f"no data.*.hdf5 in {args.src}")
    times = []
    for p in files:
        with h5py.File(p, "r") as f:
            times.append(float(f.attrs["time"]))
    order = sorted(range(len(files)), key=lambda i: times[i])
    os.makedirs(args.dst, exist_ok=True)

    numbers = {}
    for pos, i in enumerate(order):
        if args.numbering == "index":
            n = args.n0 + pos
        else:
            x = (times[i] - args.t0) / args.dt
            n = args.n0 + int(round(x))
            # plot files are written at the first step after t0 + k*dt, so the time is
            # up to one time step later than the frame time
            if abs(x - round(x)) > 0.25 or n < 0:
                print(f"skip {files[i]}: time {times[i]:.6g} is not on the frame grid t0 + k*dt")
                continue
        if n in numbers:
            print(f"skip {files[i]}: frame {n} already taken by {numbers[n]}")
            continue
        numbers[n] = files[i]
        dst = os.path.join(args.dst, f"data.{n:04d}.dbl")
        t, shape, nlev = convert(files[i], dst, args.level)
        print(f"{os.path.basename(files[i])} t={t:.6g} levels={nlev} -> {os.path.basename(dst)}")

    if numbers:
        nk, nj, ni = shape
        print(f"image-gen [dimensions]: radius={ni} latitude={nj} longitude={nk}; "
              f"[dbls]: frames {min(numbers)}..{max(numbers)}")


if __name__ == "__main__":
    main()
