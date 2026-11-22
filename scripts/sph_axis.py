#!/usr/bin/env python3
"""Orientation of the spheromak core in a static-grid frame: does the flux rope rotate?

Sarkar et al. (2024, ApJS 270, 7) find EUHFORIA spheromaks rotate by up to 90 deg before
1 au (mostly below 0.3 au), less for denser spheromaks (1e-18 -> 5e-17 kg/m3: 90 -> 35 deg).
Here the core is the low-plasma-beta part of the ejecta (the 0.5 % lowest-beta cells among those at
r > 0.3 au with |B| r^2 above 3x the median, beta-weighted centroid); the axis is the mean field in
the cells within 0.04 au of that centroid, projected on the plane perpendicular to the radial
direction. Angle of the core (axial) field: 0 = +phi (west), 90 = -theta (north), +-180 = -phi
(east). solarwind-src/spheromak.h puts the symmetry axis along e_r x a with a the tilt
direction, so tilt 90 starts at +-180 and tilt 0 at -90; the rotation is the difference.

Usage: python3 scripts/sph_axis.py [--nx 64,60,180] FRAME.dbl...
"""
import argparse
import math

import numpy as np

R0, R1, TH0, TH1 = 0.1, 1.7, math.pi / 6, 5 * math.pi / 6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("frames", nargs="+")
    ap.add_argument("--nx", default="64,60,180")
    ap.add_argument("--sector", default="-30,60,-35,45,0.25,1.4",
                    help="HEEQ lon min,max, lat min,max (deg), r min,max (au) to search in (the CME sector)")
    a = ap.parse_args()
    nx1, nx2, nx3 = (int(x) for x in a.nx.split(","))
    r = R0 + (np.arange(nx1) + 0.5) * (R1 - R0) / nx1
    th = TH0 + (np.arange(nx2) + 0.5) * (TH1 - TH0) / nx2
    ph = (np.arange(nx3) + 0.5) * 2 * math.pi / nx3
    P, T, R = np.meshgrid(ph, th, r, indexing="ij")          # (nx3, nx2, nx1)
    for f in a.frames:
        d = np.fromfile(f, "<f8")[: 8 * nx1 * nx2 * nx3].reshape(8, nx3, nx2, nx1)
        rho, b1, b2, b3, prs = d[0], d[4], d[5], d[6], d[7]
        b2sum = b1 ** 2 + b2 ** 2 + b3 ** 2
        beta = 2 * prs / np.maximum(b2sum, 1e-30)
        br2 = np.sqrt(b2sum) * R ** 2
        l0, l1, b0, b1_, r0, r1 = (float(x) for x in a.sector.split(","))
        lon = (np.degrees(P) - 180 + 180) % 360 - 180; lat = 90 - np.degrees(T)
        sec = (lon >= l0) & (lon <= l1) & (lat >= b0) & (lat <= b1_) & (R >= r0) & (R <= r1)
        ok = sec & (br2 > 2 * np.median(br2[sec]))  # ejecta + sheath: field well above ambient
        thr = np.quantile(beta[ok], 0.005)
        core = ok & (beta <= thr)
        w = 1.0 / beta[core]
        # centroid in Cartesian
        x = (R * np.sin(T) * np.cos(P))[core]; y = (R * np.sin(T) * np.sin(P))[core]; z = (R * np.cos(T))[core]
        cx, cy, cz = (np.sum(w * c) / w.sum() for c in (x, y, z))
        rc = math.sqrt(cx * cx + cy * cy + cz * cz)
        tc = math.acos(cz / rc); pc = math.atan2(cy, cx) % (2 * math.pi)
        X = R * np.sin(T) * np.cos(P); Y = R * np.sin(T) * np.sin(P); Z = R * np.cos(T)
        near = (X - cx) ** 2 + (Y - cy) ** 2 + (Z - cz) ** 2 < 0.04 ** 2
        bt, bp = b2[near].mean(), b3[near].mean()
        bmag = np.sqrt(b2sum[near]).mean()
        ang = math.degrees(math.atan2(-bt, bp))
        print(f"{f}: core at r {rc:.2f} au, lat {90 - math.degrees(tc):+.0f}, grid lon {math.degrees(pc):.0f} "
              f"(HEEQ {math.degrees(pc) - 180:+.0f}); beta_min {thr:.3f}; axis angle {ang:+.0f} deg "
              f"(0 = west/tilt 90, 90 = north); |B_perp|/|B| {math.hypot(bt, bp) / bmag:.2f}")


if __name__ == "__main__":
    main()
