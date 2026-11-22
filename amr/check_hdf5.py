# Print per-level boxes, cell counts and rho/vr ranges of a PLUTO-Chombo HDF5 plot file.
# Usage: python3 amr/check_hdf5.py [out/data.NNNN.hdf5]   (default: last file in out/)
import glob
import sys

import h5py
import numpy as np

path = sys.argv[1] if len(sys.argv) > 1 else sorted(glob.glob("out/data.*.hdf5"))[-1]
f = h5py.File(path, "r")
nvar = int(f.attrs["num_components"])
names = [f.attrs[f"component_{i}"].decode() for i in range(nvar)]
print(path, "time", f.attrs["time"], "levels", f.attrs["num_levels"])
for l in range(f.attrs["num_levels"]):
    g = f[f"level_{l}"]
    data = g["data:datatype=0"][:]
    boxes = g["boxes"][:]
    per_var = {n: [] for n in names}
    off = 0
    for b in boxes:
        n = (b[3] - b[0] + 1) * (b[4] - b[1] + 1) * (b[5] - b[2] + 1)
        for v in range(nvar):
            per_var[names[v]].append(data[off + v * n: off + (v + 1) * n])
        off += n * nvar
    rho = np.concatenate(per_var["rho"])
    vr = np.concatenate(per_var["vx1"])
    print(f"level {l}: {len(boxes)} boxes, {rho.size} cells, finite={np.isfinite(data).all()}, "
          f"rho [{rho.min():.3g}, {rho.max():.3g}], vr [{vr.min():.3g}, {vr.max():.3g}] au/day")
