#!/usr/bin/env python3
"""Cone CMEs of an SWPC cone2bc bnd.nc: direction, half width, speed and inner-boundary time,
and the spheromak.ini parameters that follow from them by a fixed rule.

The cone cells are DP > 0. They are split into CMEs by connected components in (time, lon,
lat) (periodic in longitude). For each CME, at the frame of the largest footprint:
  lat, lon   HEEQ direction = area-weighted mean unit vector of the footprint (X3 = HEEQ + 180)
  halfwidth  angular radius of a cap with the footprint's solid angle
  V3D        cone speed (V1 of the cone cells)
  t0         time the sphere front touches r_b, h from obsdate: the time of the first frame
             with cone cells minus half a frame step
The rule for the spheromak: v = VFAC * V3D (default 0.30: the Oct 2024 calibration, v 500 km/s for
V3D 1669; 0.43 is the radial speed of Scolini et al. 2019), the same lat, lon, halfwidth and t0;
flux (default 1.2e14 Wb), rho (3e-18 kg/m3, Oct 2024 calibration), T, tilt, helicity fixed.
earth_deg is the angle between the CME direction and Earth (HEEQ lat B0 is ignored, < 7.3 deg);
eta_h a ballistic arrival hour from obsdate at 1 au with v.

Usage: python3 scripts/cone_params.py BND.nc [--ini OUT.ini --pick K --vfac 0.30 --flux 1.2e14 --rho 3e-18]   (K: CME index, default
the Earth-hitting one (earth_deg < halfwidth) with the earliest eta_h)
"""
import argparse
import math

import numpy as np
from netCDF4 import Dataset
from scipy import ndimage

AU_KM = 1.495978707e8
DEFAULTS = dict(rho=3e-18, T=8e5, flux=1.2e14, tilt=90, helicity=-1)


def cones(path, vfac=0.30):
    with Dataset(path) as f:
        dp = np.array(f["DP"][:, 0]) > 0                  # (time, lon, lat)
        v1 = np.array(f["V1"][:, 0])
        t = np.array(f["TIME"][:]) / 3600.0
        th = np.array(f["X2"][0])                         # colatitude, rad
        ph = np.array(f["X3"][0])                         # HEEQ + 180, rad
        obs = f.getncattr("obsdate_cal")
    lab, n = ndimage.label(dp, structure=np.ones((3, 3, 3)))
    # periodic longitude: merge labels touching across 0/360
    for a, b in zip(lab[:, 0].ravel(), lab[:, -1].ravel()):
        if a and b and a != b:
            lab[lab == b] = a
    dth = th[1] - th[0]
    dph = ph[1] - ph[0]
    area = np.sin(th)[None, :] * dth * dph * np.ones((len(ph), 1))   # (lon, lat)
    xyz = np.stack([np.sin(th)[None, :] * np.cos(ph)[:, None],
                    np.sin(th)[None, :] * np.sin(ph)[:, None],
                    np.cos(th)[None, :] * np.ones((len(ph), 1))])
    step = np.median(np.diff(t))
    out = []
    for k in sorted(set(lab[lab > 0].ravel())):
        m = lab == k
        frames = np.flatnonzero(m.any(axis=(1, 2)))
        i = frames[np.argmax([(m[j] * area).sum() for j in frames])]
        w = m[i] * area
        omega = w.sum()
        c = (xyz * w).sum(axis=(1, 2))
        c /= np.linalg.norm(c)
        lat = math.degrees(math.asin(c[2]))
        lon = (math.degrees(math.atan2(c[1], c[0])) - 180.0 + 180.0) % 360.0 - 180.0
        hw = math.degrees(math.acos(max(-1.0, 1 - omega / (2 * math.pi))))
        v3d = float(np.median(v1[m])) / 1e3
        t0 = t[frames[0]] - step / 2
        earth = math.degrees(math.acos(math.cos(math.radians(lat)) * math.cos(math.radians(lon))))
        v = vfac * v3d
        eta = t0 + 0.9 * AU_KM / v / 3600.0
        out.append(dict(k=len(out), lat=lat, lon=lon, halfwidth=hw, V3D=v3d, v=v, t0=t0,
                        earth_deg=earth, eta_h=eta, frames=len(frames)))
    return obs, out


def pick(cs):
    hit = [c for c in cs if c["earth_deg"] < c["halfwidth"]]
    return min(hit or cs, key=lambda c: c["eta_h"]) if cs else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bnd")
    ap.add_argument("--ini")
    ap.add_argument("--pick", type=int)
    ap.add_argument("--vfac", type=float, default=0.30)
    ap.add_argument("--flux", type=float, default=DEFAULTS["flux"])
    ap.add_argument("--rho", type=float, default=DEFAULTS["rho"])
    a = ap.parse_args()
    DEFAULTS.update(flux=a.flux, rho=a.rho)
    obs, cs = cones(a.bnd, a.vfac)
    print(f"{a.bnd}: obsdate {obs}, {len(cs)} cone CME(s)")
    for c in cs:
        print("  #{k}: lat {lat:+5.1f} lon {lon:+6.1f} halfwidth {halfwidth:4.1f} V3D {V3D:5.0f} -> v {v:4.0f} "
              "t0 {t0:+6.1f} h, {earth_deg:5.1f} deg from Earth, ballistic 1 au {eta_h:+6.1f} h".format(**c))
    if a.ini:
        c = cs[a.pick] if a.pick is not None else pick(cs)
        with open(a.ini, "w") as f:
            f.write(f"# cone #{c['k']} of {a.bnd} (obsdate {obs}): v = {a.vfac:g} V3D, V3D = {c['V3D']:.0f} km/s\n")
            for key in ("t0", "lat", "lon", "halfwidth", "v"):
                f.write(f"{key} {c[key]:.4g}\n")
            for key, val in DEFAULTS.items():
                f.write(f"{key} {val:g}\n")
        print(f"-> {a.ini} (cone #{c['k']})")


if __name__ == "__main__":
    main()
