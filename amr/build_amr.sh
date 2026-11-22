#!/bin/bash
# Build PLUTO-Chombo (adaptive mesh refinement) for this repository.
# Follows chapter 13 of the PLUTO 4.4 User's Guide:
#   HDF5 < 1.8.14 (parallel)  ->  Chombo 3.2 + PLUTO patch  ->  PLUTO with makefile.chombo
#
# Usage:  amr/build_amr.sh [deps|hdf5|chombo|pluto|all]      (default: all)
#
# Environment (all optional):
#   AMR_HOME        where libraries are built           (default: ~/amr)
#   JOBS            parallel make jobs                  (default: nproc)
#   PLUTO_TARBALL   PLUTO distribution with Lib/chombo-3.2-patch.tar.gz
#                   (default: $AMR_HOME/src/pluto-4.4-patch4.tar.gz, downloaded if missing)
#   CHOMBO_COMMIT   Chombo_3.2 git commit               (default: pinned below)
#   AMR_TAGGING     solarwind: shocks + current sheet (solarwind-src/amr-tagging.h)
#                   lohner:    PLUTO default (2nd derivative of energy)   (default: solarwind)
#
# Result: build/amr/pluto  (run it from a directory with pluto.ini and bnds/, see amr/README.md)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
AMR_HOME="${AMR_HOME:-$HOME/amr}"
JOBS="${JOBS:-$(nproc)}"
SRC_DIR="$AMR_HOME/src"
HDF5_VERSION=1.8.13
HDF5_URL="https://support.hdfgroup.org/ftp/HDF5/releases/hdf5-1.8/hdf5-$HDF5_VERSION/src/hdf5-$HDF5_VERSION.tar.gz"
HDF5_PREFIX="$AMR_HOME/hdf5-parallel"
CHOMBO_URL="https://github.com/applied-numerical-algorithms-group-lbnl/Chombo_3.2.git"
CHOMBO_COMMIT="${CHOMBO_COMMIT:-3ba246b1e29608922e30a8afcca8b4a064da7bb1}"
CHOMBO_DIR="$AMR_HOME/Chombo-3.2"
PLUTO_URL="https://plutocode.ph.unito.it/Downloads/pluto-4.4-patch4.tar.gz"
PLUTO_TARBALL="${PLUTO_TARBALL:-$SRC_DIR/pluto-4.4-patch4.tar.gz}"
CHOMBO_CONFIG="DIM=3 MPI=TRUE OPT=TRUE DEBUG=FALSE"
BUILD_DIR="$REPO/build/amr"
AMR_TAGGING="${AMR_TAGGING:-solarwind}"

log() { echo -e "\n=== [$(date +%T)] $*"; }

step_deps() {
  log "system packages"
  local pkgs="build-essential gfortran csh perl git curl zlib1g-dev openmpi-bin libopenmpi-dev libnetcdf-dev"
  local missing=""
  for p in $pkgs; do dpkg -s "$p" >/dev/null 2>&1 || missing="$missing $p"; done
  # h5py (amr/check_hdf5.py, scripts/earth_series.py) may come from pip as well
  python3 -c "import h5py" 2>/dev/null || missing="$missing python3-h5py"
  if [ -z "$missing" ]; then echo "all present"; return; fi
  echo "installing:$missing"
  local SUDO=""; [ "$(id -u)" = 0 ] || SUDO="sudo"
  $SUDO apt-get install -y $missing
}

step_hdf5() {
  if [ -f "$HDF5_PREFIX/lib/libhdf5.a" ]; then log "HDF5 already in $HDF5_PREFIX"; return; fi
  log "HDF5 $HDF5_VERSION (parallel, static) -> $HDF5_PREFIX"
  mkdir -p "$SRC_DIR"; cd "$SRC_DIR"
  [ -f "hdf5-$HDF5_VERSION.tar.gz" ] || curl -fL -o "hdf5-$HDF5_VERSION.tar.gz" "$HDF5_URL"
  rm -rf "hdf5-$HDF5_VERSION"; tar xzf "hdf5-$HDF5_VERSION.tar.gz"
  cd "hdf5-$HDF5_VERSION"
  # MPI_LB/MPI_UB were removed in MPI-3 (OpenMPI >= 4): build the same
  # "outer_type placed at displacement[1], extent displacement[2]" type with
  # MPI_Type_create_hindexed + MPI_Type_create_resized.
  python3 - src/H5Smpio.c <<'EOF'
import sys, re
path = sys.argv[1]
src = open(path).read()
pattern = re.compile(r"            old_types\[0\] = MPI_LB;.*?&inner_type\);    /\* new type \*/\n", re.S)
replacement = """            {
                MPI_Datatype placed_type;
                int one = 1;
                MPI_Aint start_disp = displacement[1];
                mpi_code = MPI_Type_create_hindexed(1, &one, &start_disp, outer_type, &placed_type);
                if(mpi_code == MPI_SUCCESS) {
                    mpi_code = MPI_Type_create_resized(placed_type, 0, displacement[2], &inner_type);
                    MPI_Type_free(&placed_type);
                }
            }
"""
new, n = pattern.subn(replacement, src)
assert n == 1, "H5Smpio.c patch did not apply"
open(path, "w").write(new)
EOF
  CC=mpicc ./configure --prefix="$HDF5_PREFIX" --enable-parallel --disable-shared \
    --disable-fortran --disable-cxx > configure.log 2>&1 || { tail -30 configure.log; exit 1; }
  make -j"$JOBS" > make.log 2>&1 || { tail -40 make.log; exit 1; }
  make install > install.log 2>&1
  echo "installed: $(ls "$HDF5_PREFIX/lib")"
}

# The PLUTO patch (LevelGodunov.cpp) and Src/Chombo/Patch{Euler,CTU}.cpp call
# FluxBox::resize(), which existed in the SVN revision of Chombo 3.2 the patch
# was made for. In the GitHub Chombo_3.2 both its declaration and definition
# are commented out: restore them.
restore_fluxbox_resize() {
  python3 - lib/src/BoxTools/FluxBox.H lib/src/BoxTools/FluxBox.cpp <<'EOF'
import sys
h, cpp = sys.argv[1], sys.argv[2]
text = open(h).read()
if "  //void resize(const Box& bx, int n=1);" in text:
    open(h, "w").write(text.replace("  //void resize(const Box& bx, int n=1);",
                                    "  void resize(const Box& bx, int n=1);"))
text = open(cpp).read()
start = text.find("/*\nvoid\nFluxBox::resize(")
if start >= 0:
    end = text.index("*/\n", start)
    text = text[:start] + text[start + 3:end] + text[end + 3:]
    open(cpp, "w").write(text)
assert "\nFluxBox::resize(" in open(cpp).read() and "  void resize(" in open(h).read()
EOF
}

step_chombo() {
  log "Chombo 3.2 ($CHOMBO_CONFIG) in $CHOMBO_DIR"
  mkdir -p "$SRC_DIR"
  if [ ! -d "$CHOMBO_DIR/.git" ]; then
    git clone "$CHOMBO_URL" "$CHOMBO_DIR"
  fi
  cd "$CHOMBO_DIR"
  [ -f .pluto-patch-applied ] || git checkout -q "$CHOMBO_COMMIT"
  echo "Chombo commit: $(git rev-parse HEAD)"

  if [ ! -f .pluto-patch-applied ]; then
    if [ ! -f "$PLUTO_TARBALL" ]; then
      echo "downloading $PLUTO_URL"
      # plutocode.ph.unito.it does not send its intermediate certificate;
      # if this fails, download the tarball manually and set PLUTO_TARBALL.
      curl -fL -o "$PLUTO_TARBALL" "$PLUTO_URL" || {
        rm -f "$PLUTO_TARBALL"
        echo "Could not download $PLUTO_URL (the server's certificate chain is incomplete)."
        echo "Download it in a browser and rerun with PLUTO_TARBALL=/path/to/pluto-4.4-patch4.tar.gz"
        exit 1; }
    fi
    local tmp; tmp="$(mktemp -d)"
    tar xzf "$PLUTO_TARBALL" -C "$tmp" --wildcards '*/Lib/chombo-3.2-patch.tar.gz' 2>/dev/null
    tar xzf "$tmp"/*/Lib/chombo-3.2-patch.tar.gz -C "$CHOMBO_DIR"
    rm -rf "$tmp"
    restore_fluxbox_resize
    git status --short | head -50 > .pluto-patch-applied
    echo "PLUTO patch applied ($(wc -l < .pluto-patch-applied) files changed)"
  fi

  cat > lib/mk/Make.defs.local <<EOF
## generated by amr/build_amr.sh
DIM           = 3
DEBUG         = FALSE
OPT           = TRUE
PRECISION     = DOUBLE
PROFILE       = FALSE
CXX           = g++
FC            = gfortran
MPI           = TRUE
MPICXX        = mpicxx
USE_HDF       = TRUE
HDFINCFLAGS   = -I$HDF5_PREFIX/include
HDFLIBFLAGS   = -L$HDF5_PREFIX/lib -lhdf5 -lz
HDFMPIINCFLAGS= -I$HDF5_PREFIX/include
HDFMPILIBFLAGS= -L$HDF5_PREFIX/lib -lhdf5 -lz
cxxoptflags   = -O3
foptflags     = -O3
# g++ >= 6 defaults to C++14+ which Chombo 3.2 sources predate
cxxcppflags   = -std=gnu++11
EOF
  cd lib
  make -j"$JOBS" $CHOMBO_CONFIG lib > "$AMR_HOME/chombo-make.log" 2>&1 \
    || { grep -n -E "error|Error" "$AMR_HOME/chombo-make.log" | head -40; exit 1; }
  ls -la "$CHOMBO_DIR"/lib/lib*.a
}

step_pluto() {
  log "PLUTO-Chombo -> $BUILD_DIR"
  mkdir -p "$BUILD_DIR"; cd "$BUILD_DIR"
  (cd "$CHOMBO_DIR/lib" && make $CHOMBO_CONFIG vars) > make.vars
  # makefile.chombo with what setup.py --with-chombo would insert for definitions.h
  # (MHD, IDEAL EOS, LINEAR reconstruction, EULER time stepping)
  sed -e "s|^ARCH .*|ARCH         = Linux.mpicc.defs|" \
      -e "s|^PLUTO_DIR .*|PLUTO_DIR    = $REPO|" \
      "$REPO/Src/Templates/makefile.chombo" > makefile
  python3 - "$BUILD_DIR/makefile" <<'EOF'
import sys
path = sys.argv[1]
text = open(path).read()
marker = "#   Additional_object_files_here   ! dont change this line\n# ---------------------------------------------------------\n"
extra = ("\nOBJ += plm_states.o\nOBJ += vec_pot_diff.o\nOBJ += PatchEuler.o\nOBJ += update_stage.o\n"
         "include $(SRC)/MHD/makefile\ninclude $(SRC)/EOS/Ideal/makefile\n")
assert marker in text
open(path, "w").write(text.replace(marker, marker + extra, 1))
EOF
  # PLUTO-Chombo's PatchEuler works only with RK2 (with EULER the per-patch
  # flag array is not allocated in LevelPluto.cpp and advanceStep() aborts).
  # Use the repository definitions.h with TIME_STEPPING RK2; "-I." comes first
  # in makefile.chombo, so this copy shadows the one in the repository root.
  sed -E 's/^(#define[[:space:]]+TIME_STEPPING[[:space:]]+)[A-Z0-9_]+/\1RK2/' \
    "$REPO/definitions.h" > definitions.h
  grep -q '^#define *TIME_STEPPING *RK2' definitions.h
  if [ "$AMR_TAGGING" = solarwind ]; then
    # refinement on shocks (-div v) and the heliospheric current sheet
    # (B_r sign change), solarwind-src/amr-tagging.h, see amr/README.md
    printf '\n/* PLUTO-Chombo refinement criterion: solarwind-src/amr-tagging.h */\n#define SOLARWIND_TAGGING YES\n' >> definitions.h
    # AMR_TAG_REGION="PHI_MIN PHI_MAX RMIN": refine only there (grid longitude in deg, Earth at 180)
    if [ -n "${AMR_TAG_REGION:-}" ]; then
      read -r pmin pmax rmin <<< "$AMR_TAG_REGION"
      printf '#define SOLARWIND_TAG_PHI_MIN %s\n#define SOLARWIND_TAG_PHI_MAX %s\n#define SOLARWIND_TAG_RMIN %s\n' \
        "$pmin" "$pmax" "$rmin" >> definitions.h
    fi
  fi
  rm -f *.o   # definitions.h changed
  # init.c and solarwind-src/ are taken from the repository root
  cat > local_make <<'EOF'
VPATH        += $(PLUTO_DIR)
INCLUDE_DIRS += -I$(PLUTO_DIR)
LDFLAGS      += -lnetcdf -lm
EOF
  make -j"$JOBS" pluto > make.log 2>&1 || { grep -n -E "error|Error" -A3 make.log | head -60; exit 1; }
  ls -la "$BUILD_DIR/pluto"
}

case "${1:-all}" in
  deps)   step_deps ;;
  hdf5)   step_hdf5 ;;
  chombo) step_chombo ;;
  pluto)  step_pluto ;;
  all)    step_deps; step_hdf5; step_chombo; step_pluto ;;
  *) echo "usage: $0 [deps|hdf5|chombo|pluto|all]"; exit 2 ;;
esac
