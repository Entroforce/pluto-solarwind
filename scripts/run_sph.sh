#!/bin/bash
# Spheromak forecast restarted from a spun-up static background, then the solar wind at Earth.
#
# Usage: scripts/run_sph.sh BKG_DIR RUN_DIR OUT.txt NP [key value ...]
#   BKG_DIR  background run: pluto.ini (forecast ini), bnds/bnd.nc, out/{data.0010.dbl,grid.out,
#            dbl.out,restart.out} (scripts/run_bkg.sh or scripts/run_forecast.py --mode const)
#   key value  spheromak.ini overrides (see solarwind-src/spheromak.h); defaults: the Oct 2024
#            CME of the SWPC cone (t0 0, lat 8, lon 20, halfwidth 45), v 718, flux 5e13, tilt 90,
#            helicity -1, rho 1e-18, T 8e5
#   OUT.txt  earth_series.py --bfield: hour n*r^2 v Br Btheta Bphi (nT)
# The dbl frames are deleted after reading, except hours 24 36 48 (KEEP=... to change).
# EARTH=positions file (default: computed for the obsdate of bnd.nc with sunpy, earth_series.py
# --earth-from-bnd), PLUTO=binary (default repo ./pluto).
set -eu
REPO="$(cd "$(dirname "$0")/.." && pwd)"
BKG="$(realpath "$1")"; RUN="$(realpath -m "$2")"; OUT="$(realpath -m "$3")"; NP="$4"; shift 4
EARTH="${EARTH:-}"
PLUTO_BIN="${PLUTO:-$REPO/pluto}"
NX1=$(awk '$1 == "X1-grid" {print $4}' "$BKG/pluto.ini")

rm -rf "$RUN"; mkdir -p "$RUN/out" "$RUN/bnds"
cp "$BKG/pluto.ini" "$RUN/"; cp "$BKG/bnds/bnd.nc" "$RUN/bnds/"; cp "$PLUTO_BIN" "$RUN/pluto"
# CFLVAR=1.1: adaptive time step (CFL 0.8, may grow 10 % per step) instead of the fixed
# dt = 5e-4 d (CFL_max_var 1.0); needed when the spheromak field is strong (v_A ~ 10^4 km/s)
[ -n "${CFLVAR:-}" ] && sed -i -E "s/^CFL_max_var .*/CFL_max_var      $CFLVAR/" "$RUN/pluto.ini"
# RESTART=N: restart from background frame N (day N, default 10), for a CME whose front
# reaches r_b before obsdate (t0 < 0, needs N <= 10 + t0/24); hours still count from t = 10 d
RS=${RESTART:-10}
cp "$BKG/out/data.$(printf %04d "$RS").dbl" "$BKG/out/grid.out" "$BKG/out/restart.out" "$RUN/out/"
head -$((RS + 1)) "$BKG/out/dbl.out" > "$RUN/out/dbl.out"
declare -A P=([t0]=0 [lat]=8 [lon]=20 [v]=718 [halfwidth]=45 [rho]=1e-18 [T]=8e5 [flux]=5e13
              [tilt]=90 [helicity]=-1)
while [ $# -ge 2 ]; do P[$1]=$2; shift 2; done
for k in "${!P[@]}"; do echo "$k ${P[$k]}"; done > "$RUN/spheromak.ini"

cd "$RUN"
set +e  # mpirun sometimes ends the script after PLUTO is done (parallel runs); keep going
start=$(date +%s)
setsid mpirun --oversubscribe -n "$NP" ./pluto -restart "$RS" > pluto.log 2>&1 || echo "PLUTO exit $?" >> pluto.log
echo "pluto $(( $(date +%s) - start )) s" >> pluto.log
mkdir -p "$(dirname "$OUT")"
if [ -z "$EARTH" ]; then
    EARTH="$RUN/earth.txt"
    python3 "$REPO/scripts/earth_series.py" --earth-from-bnd bnds/bnd.nc "$EARTH" >> pluto.log 2>&1
fi
python3 "$REPO/scripts/earth_series.py" --earth "$EARTH" --nx1 "$NX1" --bfield --delete --dbl-out out/dbl.out \
    --keep "${KEEP:-24,36,48}" "$OUT" out/data.*.dbl >> pluto.log 2>&1
cp spheromak.ini "${OUT%.txt}.ini"
echo "done $RUN -> $OUT"
