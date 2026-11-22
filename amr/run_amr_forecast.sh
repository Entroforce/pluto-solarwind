#!/bin/bash
# Full forecast with PLUTO-Chombo (AMR), the same scheme as scripts/run_forecast.py --mode const:
#   1) background: t = 0 .. 10 days (amr/pluto_b_amr.ini), checkpoint files chk.NNNN.hdf5
#   2) forecast:   restart from the last checkpoint, t = 10 .. 15 days (amr/pluto_amr.ini),
#                  a plot file every hour of model time
#   3) HDF5 -> dbl (amr/hdf5_to_dbl.py), image-gen ru + en, ffmpeg video (amr/render_amr.sh)
#
# Usage: amr/run_amr_forecast.sh RUN_DIR RESULTS_DIR [ranks] [nx1] [level]
#   RUN_DIR      work directory (keep the path short); bnds/bnd.nc of the repo is used
#   RESULTS_DIR  images and video go to RESULTS_DIR/amr and RESULTS_DIR/amr-en
#   ranks        MPI ranks (default 8)
#   nx1          base radial cells (default 64 for tests; 512 = production grid)
#   level        image grid level for the conversion (default 0 = base grid)
#   FORECAST_DAYS=N  forecast length in days (default 5; 2 is enough for a quick CME test)
#   BND=path         bnd.nc to use (default bnds/bnd.nc)
# Steps already done are skipped; after a crash just rerun the same command: the background
# continues from its last daily checkpoint, the forecast from its last 0.25-day checkpoint.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUN="$1"
RES="$2"
NP="${3:-8}"
NX1="${4:-64}"
LEVEL="${5:-0}"
MPI=(mpirun --oversubscribe -n "$NP")

[ -x "$REPO/build/amr/pluto" ] || { echo "build first: amr/build_amr.sh"; exit 1; }
BND="$(realpath "${BND:-$REPO/bnds/bnd.nc}")"   # BND=path/to/bnd.nc to use another file (e.g. a CME run)
[ -f "$BND" ] || { echo "no $BND: run scripts/download_bnds.py --prepare DATE"; exit 1; }

mkdir -p "$RUN/bnds" "$RUN/out" "$RUN/out-b"
cd "$RUN"
cp "$REPO/build/amr/pluto" .
cp "$BND" bnds/bnd.nc
# SPH_INI=path: spheromak CME instead of the cone frames (solarwind-src/spheromak.h); it is
# inactive before its t0, so the background phase is not affected
[ -n "${SPH_INI:-}" ] && cp "$SPH_INI" spheromak.ini
for ini in pluto_b_amr.ini pluto_amr.ini; do
  sed -E "s/^(X1-grid +1 +[^ ]+ +)[0-9]+/\1$NX1/" "$REPO/amr/$ini" > "$ini"
done
# FORECAST_DAYS=2 for a quick test (the CME of the example reaches Earth after ~28 h);
# +0.02 day: Chombo stops up to one step before tstop, this keeps the last hourly frame
TSTOP=$(awk -v d="${FORECAST_DAYS:-5}" 'BEGIN { printf "%.2f", 10 + d + 0.02 }')
sed -i -E "s/^tstop .*/tstop            $TSTOP/" pluto_amr.ini

log() { echo "[$(date '+%F %T')] $*"; }

if [ ! -f background.done ]; then
  # resume from the last daily checkpoint after a crash (chk.0000 = t=0 is written first)
  resume=()
  if ls out-b/chk.*.hdf5 >/dev/null 2>&1; then
    n=$(ls out-b/chk.*.hdf5 | sort | tail -1 | sed 's/.*chk\.\([0-9]*\)\.hdf5/\1/')
    [ "$((10#$n))" -gt 0 ] && resume=(-restart "$((10#$n))")
  fi
  log "background t=0..10, $NP ranks, X1=$NX1 ${resume[*]}"
  "${MPI[@]}" ./pluto -i pluto_b_amr.ini "${resume[@]}" > background.log 2>&1
  cp "$(ls -t out-b/pout.0 out/pout.0 2>/dev/null | head -1)" background.pout
  touch background.done
fi
# background output stays in out-b/ (its last plot file is close to t=10 and would take
# frame 10); the forecast reads the checkpoint from its own output dir out/
last_chk=$(ls out-b/chk.*.hdf5 | sort | tail -1)
nchk=$(basename "$last_chk" .hdf5 | sed 's/chk\.//')
cp -n "$last_chk" out/
log "background done: $(grep -a 'coarse step' background.pout | tail -1)"

if [ ! -f forecast.done ]; then
  # the forecast writes a checkpoint every 0.25 day into out/: after a crash continue from
  # the latest one (at first that is the copied background checkpoint)
  fchk=$(ls out/chk.*.hdf5 | sort | tail -1)
  nf=$(basename "$fchk" .hdf5 | sed 's/chk\.//')
  log "forecast t=10..$TSTOP from $fchk"
  "${MPI[@]}" ./pluto -i pluto_amr.ini -restart "$((10#$nf))" > forecast.log 2>&1
  cp "$(ls -t out/pout.0 out-b/pout.0 2>/dev/null | head -1)" forecast.pout
  touch forecast.done
fi
log "forecast done: $(grep -a 'coarse step' forecast.pout | tail -1)"

[ -n "${SKIP_RENDER:-}" ] && { log "done (SKIP_RENDER: no images)"; exit 0; }
bash "$REPO/amr/render_amr.sh" "$RUN" "$RES/amr" "$LEVEL" time ru
bash "$REPO/amr/render_amr.sh" "$RUN" "$RES/amr-en" "$LEVEL" time en
log "done: $RES/amr $RES/amr-en"
