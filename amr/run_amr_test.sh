#!/bin/bash
# Short PLUTO-Chombo smoke test: build/amr/pluto with amr/pluto_amr_test.ini
# (X1 = 64 base cells, 1 refinement level, plot file every 10 steps), 20 steps,
# on bnds/bnd.nc; then checks every AMR level of the last plot file.
#
# Usage: amr/run_amr_test.sh [run_dir] [ranks] [steps]   (default: ~/amr/run-test, 4, 20)
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUN="${1:-$HOME/amr/run-test}"
NP="${2:-4}"
STEPS="${3:-20}"

[ -x "$REPO/build/amr/pluto" ] || { echo "build first: amr/build_amr.sh"; exit 1; }
[ -f "$REPO/bnds/bnd.nc" ] || { echo "no bnds/bnd.nc: run scripts/download_bnds.py --prepare DATE"; exit 1; }

rm -rf "$RUN"; mkdir -p "$RUN/bnds" "$RUN/out"
cp "$REPO/build/amr/pluto" "$REPO/amr/pluto_amr_test.ini" "$RUN/"
cp "$REPO/bnds/bnd.nc" "$RUN/bnds/"
cd "$RUN"
start=$(date +%s)
set +e
mpirun --oversubscribe -n "$NP" ./pluto -i pluto_amr_test.ini -maxsteps "$STEPS" > run.log 2>&1
rc=$?
set -e
echo "exit $rc in $(( $(date +%s) - start ))s, dir $RUN"
grep "coarse step" out/pout.0 | tail -2
[ $rc -eq 0 ] || { tail -20 run.log; exit $rc; }
python3 "$REPO/amr/check_hdf5.py" "$(ls out/data.*.hdf5 | tail -1)"
