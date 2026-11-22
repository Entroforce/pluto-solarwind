#!/bin/bash
# Static background spin-up (t = -10..0 days) for one boundary file, to restart forecasts
# from (scripts/run_sph.sh). Keeps the states at t = -2..0 days (frames 8-10) and the
# restart files.
#
# Usage: scripts/run_bkg.sh BND.nc RUN_DIR NP
#   TEMPLATE=dir   pluto_b.ini (background) and pluto.ini (forecast) to use; default: the
#                  repository ones with NX1 radial cells (default 64), output to ./out, no vtk
#                  (what scripts/run_forecast.py --nx1 NX1 --no-vtk writes)
#   WARM=dir:N     start from frame N (day N of the spin-up) of another background run with a
#                  similar boundary instead of from the initial condition: only 10 - N days
#                  are computed with the new boundary (N = 4: 6 days, slow 300 km/s wind
#                  crosses 1 au in 5.8 days). Check convergence with ens_bkg_check.py --steady.
set -eu
REPO="$(cd "$(dirname "$0")/.." && pwd)"
BND="$(realpath "$1")"; RUN="$(realpath -m "$2")"; NP="$3"
if [ -f "$RUN/bkg.done" ]; then echo "done before: $RUN"; exit 0; fi
rm -rf "$RUN"; mkdir -p "$RUN/out" "$RUN/bnds"
if [ -n "${TEMPLATE:-}" ]; then
    cp "$TEMPLATE/pluto_b.ini" "$TEMPLATE/pluto.ini" "$RUN/"
else
    for f in pluto_b.ini pluto.ini; do
        sed -E -e "s|^output_dir.*|output_dir ./out|" \
               -e "s|^(X1-grid[[:space:]]+1[[:space:]]+[^[:space:]]+[[:space:]]+)[0-9]+|\1${NX1:-64}|" \
               -e "s|^vtk[[:space:]].*|vtk       -1.0  -1   single_file|" "$REPO/$f" > "$RUN/$f"
    done
fi
cp "$BND" "$RUN/bnds/bnd.nc"; cp "$REPO/pluto" "$RUN/"
restart=()
if [ -n "${WARM:-}" ]; then
    wd="${WARM%:*}"; n="${WARM##*:}"; nn=$(printf %04d "$n")
    cp "$wd/out/data.$nn.dbl" "$wd/out/grid.out" "$wd/out/restart.out" "$RUN/out/"
    head -$((n + 1)) "$wd/out/dbl.out" > "$RUN/out/dbl.out"
    restart=(-restart "$n")
fi
cd "$RUN"
start=$(date +%s)
setsid mpirun --oversubscribe -n "$NP" ./pluto -i pluto_b.ini "${restart[@]}" > pluto_b.log 2>&1
# KEEPMIN=N: keep frames N..10 (default 8; 4 for a run that warm-starts others, WARM=dir:4)
for i in $(seq 0 $(( ${KEEPMIN:-8} - 1 ))); do rm -f "out/data.$(printf %04d "$i").dbl"; done
echo "background $(( $(date +%s) - start )) s ${WARM:+warm start $WARM}" > bkg.done
