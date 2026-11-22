#!/usr/bin/env python3
"""Spheromak runs at Earth vs OMNI: arrival, peak speed, Bz, and a response model.

Each SERIES.txt (earth_series.py --bfield: hour n*r^2 v Br Btheta Bphi) needs SERIES.ini
(spheromak.ini of the run) next to it. Model Bz = -B_theta (HEEQ ~ GSE within 7 deg).
Arrival: first hour with a speed jump >= --jump km/s (as compare_obs.py); if none, the hour
of the steepest rise (marked *).

With >= 5 runs a linear model y = c0 + c1 (v/100) + c2 log2(flux/1e14) + c3 log2(rho/1e-18)
is fitted for arrival, v max and Bz min (c3 dropped if rho does not vary), with leave-one-out
errors, and the parameter grid is searched for the best match to the observed values
(misfit weights: 6 h, 100 km/s, 10 nT).

Usage: python3 scripts/sph_analyze.py --omni OMNI_GSE.csv SERIES.txt... [--obs-arrival 35]
"""
import argparse
import csv
import datetime as dt
import itertools
import os
import sys

import numpy as np


def omni(path, hours=121):
    rows = [r for r in csv.reader(open(path)) if len(r) >= 4 and r[0][:1].isdigit()]
    t = [dt.datetime.strptime(r[0][:16], "%Y-%m-%dT%H:%M") for r in rows]
    a = np.array([[float(x) for x in r[1:4]] for r in rows])
    a[np.abs(a[:, 0]) > 9000, 0] = np.nan; a[a[:, 1] > 9000, 1] = np.nan; a[a[:, 2] > 900, 2] = np.nan
    h = np.array([int((x - t[0]).total_seconds() // 3600) for x in t])
    out = np.full((hours, 3), np.nan)
    for k in range(hours):
        s = h == k
        if s.any() and not np.isnan(a[s]).all():
            out[k] = np.nanmean(a[s], axis=0)
    return out  # Bz, v, n


def params(ini):
    p = {}
    for line in open(ini):
        if line.strip() and not line.startswith("#"):
            k, v = line.split()[:2]
            p[k] = float(v)
    return p


def metrics(d, o, jump):
    h, v, bz = d[:, 0], d[:, 2], -d[:, 4]
    dv = np.diff(v)
    idx = np.flatnonzero(dv >= jump)
    if len(idx):
        arr, flag = h[idx[0] + 1], ""
    else:
        arr, flag = h[np.argmax(dv[5:]) + 6], "*"
    hi = h.astype(int)
    ok = ~np.isnan(o[hi, 0])
    return dict(arr=arr, flag=flag, vmax=v.max(), bzmin=bz.min(), t_bz=h[np.argmin(bz)],
                nmax=d[:, 1].max(), corr=np.corrcoef(bz[ok], o[hi[ok], 0])[0, 1],
                bz_rmse=np.sqrt(np.mean((bz[ok] - o[hi[ok], 0]) ** 2)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("series", nargs="+")
    ap.add_argument("--omni", required=True)
    ap.add_argument("--jump", type=float, default=60.0)
    ap.add_argument("--obs-arrival", type=float, default=35.0)
    ap.add_argument("--table")
    a = ap.parse_args()
    o = omni(a.omni)
    ob = dict(arr=a.obs_arrival, vmax=np.nanmax(o[:, 1]), bzmin=np.nanmin(o[:, 0]))
    print(f"OMNI: arrival h{ob['arr']:.0f}, v max {ob['vmax']:.0f}, Bz min {ob['bzmin']:.1f} at h{np.nanargmin(o[:, 0])}")
    runs = []
    for s in a.series:
        p = params(s[:-4] + ".ini")
        d = np.loadtxt(s)
        if d.shape[1] == 7:  # HDF5 series: hour n v LEVEL Br Bth Bph
            d = np.delete(d, 3, axis=1)
        m = metrics(d, o, a.jump)
        runs.append((os.path.basename(s)[:-4], p, m))
    runs.sort(key=lambda x: (x[1]["v"], x[1]["flux"], x[1].get("rho", 1e-18)))
    hdr = "run                  v  flux    rho   tilt | arrival  v max  Bz min (h)  n max  corr Bz  RMSE Bz"
    print(hdr)
    lines = []
    for name, p, m in runs:
        line = (f"{name:18s} {p['v']:5.0f} {p['flux']:.1e} {p.get('rho', 1e-18):.0e} {p.get('tilt', 90):4.0f} | "
                f"h{m['arr']:3.0f}{m['flag']:1s} {m['vmax']:6.0f} {m['bzmin']:6.1f} (h{m['t_bz']:.0f}) "
                f"{m['nmax']:5.1f} {m['corr']:7.2f} {m['bz_rmse']:7.1f}")
        print(line); lines.append(line)
    if a.table:
        with open(a.table, "w") as f:
            f.write(hdr + "\n" + "\n".join(lines) + "\n")

    fit = [r for r in runs if r[1].get("tilt", 90) == 90]
    if len(fit) < 5:
        return
    rho_varies = len({r[1].get("rho", 1e-18) for r in fit}) > 1

    def X(v, flux, rho):
        cols = [np.ones_like(v), v / 100.0, np.log2(flux / 1e14)]
        if rho_varies:
            cols.append(np.log2(rho / 1e-18))
        return np.stack(cols, axis=-1)

    V = np.array([r[1]["v"] for r in fit]); Fl = np.array([r[1]["flux"] for r in fit])
    Rh = np.array([r[1].get("rho", 1e-18) for r in fit])
    A = X(V, Fl, Rh)
    names = ["const", "per +100 km/s", "per flux x2"] + (["per rho x2"] if rho_varies else [])
    coefs = {}
    print("\nlinear response (coefficients; leave-one-out RMS error):")
    for key in ("arr", "vmax", "bzmin"):
        y = np.array([r[2][key] for r in fit])
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        loo = []
        for i in range(len(y)):
            m = np.arange(len(y)) != i
            ci = np.linalg.lstsq(A[m], y[m], rcond=None)[0]
            loo.append(A[i] @ ci - y[i])
        coefs[key] = c
        print(f"  {key:6s}: " + ", ".join(f"{n} {x:+.1f}" for n, x in zip(names, c)) +
              f"; LOO {np.sqrt(np.mean(np.square(loo))):.1f}")
    best = []
    for v, fl, rh in itertools.product(np.arange(400, 1001, 25), np.geomspace(5e13, 8e14, 25),
                                       np.geomspace(1e-18, 6e-18, 12) if rho_varies else [1e-18]):
        x = X(np.array(v, float), np.array(fl), np.array(rh))
        pr = {k: x @ c for k, c in coefs.items()}
        mis = ((pr["arr"] - ob["arr"]) / 6) ** 2 + ((pr["vmax"] - ob["vmax"]) / 100) ** 2 + ((pr["bzmin"] - ob["bzmin"]) / 10) ** 2
        best.append((mis, v, fl, rh, pr))
    best.sort(key=lambda b: b[0])
    print("\nbest predicted parameters (inside the sampled range only is trustworthy):")
    for mis, v, fl, rh, pr in best[:5]:
        print(f"  v {v:.0f} flux {fl:.2e} rho {rh:.1e}: arrival h{pr['arr']:.0f}, v max {pr['vmax']:.0f}, "
              f"Bz min {pr['bzmin']:.0f}  (misfit {mis:.2f})")


if __name__ == "__main__":
    main()
