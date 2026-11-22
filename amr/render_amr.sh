#!/bin/bash
# Convert the HDF5 output of a PLUTO-Chombo run to .dbl and draw it with image-gen
# (+ video with ffmpeg if there are enough frames).
#
# Usage: amr/render_amr.sh RUN_DIR IMAGES_DIR [level] [numbering] [lang]
#   RUN_DIR     run directory with out/data.NNNN.hdf5 and bnds/bnd.nc (start date)
#   level       output grid level for amr/hdf5_to_dbl.py (default 0)
#   numbering   time (production: frames 10.. at t = 10 + k/24) or index (tests); default time
#   lang        ru (default) or en
# The .dbl files go to RUN_DIR/dbl-L<level>/.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IG="$REPO/image-gen"
RUN="$(cd "$1" && pwd)"
IMG="$2"
LEVEL="${3:-0}"
NUMBERING="${4:-time}"
LANG_="${5:-ru}"

DBL="$RUN/dbl-L$LEVEL"
rm -rf "$DBL"
python3 "$REPO/amr/hdf5_to_dbl.py" "$RUN/out" "$DBL" --level "$LEVEL" --numbering "$NUMBERING" | tee "$RUN/convert-L$LEVEL.log"
dims=$(grep -o 'radius=[0-9]* latitude=[0-9]* longitude=[0-9]*' "$RUN/convert-L$LEVEL.log")
read -r first last < <(grep -o 'frames [0-9]*\.\.[0-9]*' "$RUN/convert-L$LEVEL.log" | sed 's/frames //; s/\.\./ /')
nframes=$(ls "$DBL" | wc -l)
cores=$(( nframes < 4 ? nframes : 4 ))

# image-gen settings: absolute resource paths, grid of the converted files
SET="$RUN/image-gen-settings-L$LEVEL.ini"
sed -e "s#=\./resources/#=$IG/resources/#" \
    -e "s/^radius=.*/$(echo "$dims" | awk '{print $1}')/" \
    -e "s/^latitude=.*/$(echo "$dims" | awk '{print $2}')/" \
    -e "s/^longitude=.*/$(echo "$dims" | awk '{print $3}')/" \
    -e "s/^cores=.*/cores=$cores/" \
    -e "s/^dbls_start=.*/dbls_start=$first/" \
    -e "s/^dbls_end=.*/dbls_end=$last/" "$IG/settings.ini" > "$SET"

# start date and hour of the forecast = obsdate of the boundary file
read -r DATE HOUR < <(python3 -c "
import netCDF4, sys
d, h = netCDF4.Dataset(sys.argv[1]).obsdate_cal.split('T')
print(d, f'{int(h[:2]):02d}:00:00')" "$RUN/bnds/bnd.nc")

rm -rf "$IMG"; mkdir -p "$IMG"
IMG="$(cd "$IMG" && pwd)"
args=("$SET" "$DBL/" "$IMG/" "$DATE" "$HOUR")
[ "$LANG_" = en ] && args+=(en)
(cd "$IG" && FREETYPE_PROPERTIES=truetype:interpreter-version=35 ./build/image-gen "${args[@]}") > "$IMG.image-gen.log" 2>&1 \
  || { tail -20 "$IMG.image-gen.log"; exit 1; }
echo "images: $(ls "$IMG"/*.png | wc -l) png in $IMG"

if [ "$nframes" -ge 15 ]; then
  ffmpeg -y -loglevel error -r 15 -f image2 -s 952x700 -i "$IMG/%d.png" -vcodec libx264 -crf 10 \
    -pix_fmt yuv420p -x264opts keyint=15 "$IMG/video.mp4"
  echo "video: $IMG/video.mp4"
fi
