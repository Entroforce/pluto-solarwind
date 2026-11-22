#!/bin/bash
# Spheromak parameter design on the ADAPT r00 background (Oct 2024 CME), two runs at a time.
# Together with the three earlier runs (v 718 / 5e13, 718 / 1.5e14, 900 / 1.5e14, rho 1e-18)
# this gives 9 points for a linear response model of arrival time, peak speed and Bz min in
# (v, log flux, log rho): how much of the cone's overestimate the radial speed removes, how
# much flux the observed Bz needs, and whether a heavier CME can carry that flux without
# arriving too early.
REPO="$(cd "$(dirname "$0")/.." && pwd)"
BKG=${BKG:-$HOME/sw-runs-adapt/20241009/const}
RES=$REPO/results/20241009/sph-grid
mkdir -p "$RES"
run() {  # name v flux rho
    [ -f "$RES/$1.txt" ] && { echo "$1 done before"; return; }
    bash "$REPO/scripts/run_sph.sh" "$BKG" "$HOME/sph/grid-$1" "$RES/$1.txt" 8 v "$2" flux "$3" rho "$4" \
        > /dev/null 2>&1 && echo "[$(date +%T)] $1 ok $(tail -1 $HOME/sph/grid-$1/pluto.log)" \
        || echo "[$(date +%T)] $1 FAILED"
}
export -f run; export REPO BKG RES
printf "%s\n" \
    "v718-f3e14-r1 718 3e14 1e-18" \
    "v500-f3e14-r1 500 3e14 1e-18" \
    "v500-f15e13-r1 500 1.5e14 1e-18" \
    "v500-f3e14-r3 500 3e14 3e-18" \
    "v600-f1e14-r2 600 1e14 2e-18" \
    "v718-f15e13-r3 718 1.5e14 3e-18" \
  | xargs -P "${PAR:-2}" -L 1 bash -c 'run "$@"' _
echo SPH_GRID_DONE
