#!/usr/bin/env python3
"""Plot v, n and Bz at Earth from earth_series.py --bfield output against OMNI.

Model Bz is taken as -B_theta (HEEQ). Use an OMNI csv with BZ_GSE (HAPI OMNI_HRO_5MIN,
parameters BZ_GSE,flow_speed,proton_density): HEEQ and GSE z differ by < 7.25 deg, GSM by up
to ~30 deg (dipole tilt). Hour 0 is the first timestamp of the csv (forecast start).

Usage: python3 scripts/compare_bz.py OMNI.csv OUT.png LABEL=series.txt [LABEL=series.txt ...]
"""
import csv
import datetime as dt
import sys

import numpy as np


def omni_hourly(path, hours=121):
    rows = [r for r in csv.reader(open(path)) if len(r) >= 4 and r[0][:1].isdigit()]
    t = [dt.datetime.strptime(r[0][:16], "%Y-%m-%dT%H:%M") for r in rows]
    a = np.array([[float(x) for x in r[1:4]] for r in rows])
    a[np.abs(a[:, 0]) > 9000, 0] = np.nan  # Bz fill 9999.99
    a[a[:, 1] > 9000, 1] = np.nan          # speed fill 99999.9
    a[a[:, 2] > 900, 2] = np.nan           # density fill 999.99
    h = np.array([int((x - t[0]).total_seconds() // 3600) for x in t])
    out = np.full((hours, 3), np.nan)
    for k in range(hours):
        sel = h == k
        if sel.any() and not np.isnan(a[sel]).all():
            out[k] = np.nanmean(a[sel], axis=0)
    return out  # Bz, v, n


def main():
    omni, png = sys.argv[1], sys.argv[2]
    runs = [s.split("=", 1) for s in sys.argv[3:]]
    o = omni_hourly(omni)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
    h = np.arange(len(o))
    ax[0].plot(h, o[:, 1], "k", lw=2, label="OMNI")
    ax[1].plot(h, o[:, 2], "k", lw=2)
    ax[2].plot(h, o[:, 0], "k", lw=2, label="OMNI Bz")
    for label, path in runs:
        d = np.loadtxt(path)
        ax[0].plot(d[:, 0], d[:, 2], label=label)
        ax[1].plot(d[:, 0], d[:, 1], label=label)
        ax[2].plot(d[:, 0], -d[:, 4], label=f"{label} -B_theta")
        bz = -d[:, 4]
        mask = ~np.isnan(o[d[:, 0].astype(int), 0])
        oz = o[d[:, 0].astype(int), 0]
        print(f"{label}: v max {d[:, 2].max():.0f} at h{int(d[np.argmax(d[:, 2]), 0])}, "
              f"Bz min {bz.min():.1f} nT at h{int(d[np.argmin(bz), 0])}, |B| max "
              f"{np.sqrt((d[:, 3:6] ** 2).sum(axis=1)).max():.1f} nT, "
              f"corr(Bz, OMNI) {np.corrcoef(bz[mask], oz[mask])[0, 1]:.2f}")
    print(f"OMNI: Bz min {np.nanmin(o[:, 0]):.1f} nT at h{int(np.nanargmin(o[:, 0]))}")
    ax[0].set_ylabel("v, km/s")
    ax[1].set_ylabel("n (model n r^2), cm^-3")
    ax[2].set_ylabel("Bz, nT")
    ax[2].axhline(0, color="gray", lw=0.5)
    ax[2].set_xlabel("hours from forecast start")
    ax[0].legend(fontsize=8)
    ax[2].legend(fontsize=8)
    fig.savefig(png, dpi=90)
    print("->", png)


if __name__ == "__main__":
    main()
