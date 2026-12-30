#!/usr/bin/env bash
# Build the MR-02 tracer solver interFoamGox (interFoam + passive GOX tracer Y_gox).
#
# Usage (OpenFOAM environment loaded first, or pass its bashrc):
#   source /usr/lib/openfoam/openfoam2412/etc/bashrc
#   bash build_solver.sh
#   bash build_solver.sh /path/to/openfoam/etc/bashrc
#
# Output: solver/bin/interFoamGox (run_sweep.py / run_overnight.py add solver/bin to PATH).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Source the OpenFOAM bashrc BEFORE enabling strict mode: the ESI v2412 bashrc
# segfaults bash on computadora's WSL when sourced under set -e.
if [ "${1:-}" != "" ]; then
  # shellcheck disable=SC1090
  source "$1" || true
fi
set -eo pipefail
if [ -z "${WM_PROJECT_DIR:-}" ]; then
  echo "OpenFOAM environment not loaded (WM_PROJECT_DIR unset)." >&2
  exit 2
fi

# Standard ESI layout ($WM_PROJECT_DIR/src) vs conda-forge layout ($WM_PROJECT_DIR/include/OpenFOAM-*/src)
SRC="${MR02_OF_SRC:-$WM_PROJECT_DIR}"
if [ ! -d "$SRC/src/finiteVolume" ]; then
  CONDA_OF="$(ls -d "$WM_PROJECT_DIR"/include/OpenFOAM-* 2>/dev/null | head -1 || true)"
  if [ -n "$CONDA_OF" ] && [ -d "$CONDA_OF/src/finiteVolume" ]; then
    ln -sfn "$CONDA_OF/src" "$WM_PROJECT_DIR/src" 2>/dev/null || true
    SRC="$WM_PROJECT_DIR"
  fi
fi

if [ ! -d "$SRC/src/finiteVolume" ] || [ ! -d "$SRC/wmake" ]; then
  echo "OpenFOAM sources/wmake not found under $SRC. Set MR02_OF_SRC to a source tree of version ${WM_PROJECT_VERSION:-?}." >&2
  exit 2
fi

echo "OpenFOAM runtime: ${WM_PROJECT_VERSION:-unknown}; building against sources in $SRC"
export FOAM_USER_APPBIN="$HERE/solver/bin"
export FOAM_USER_LIBBIN="$HERE/solver/lib"
mkdir -p "$FOAM_USER_APPBIN" "$FOAM_USER_LIBBIN"

# Ensure compiler vars are set on minimal/conda environments where etc/bashrc leaves GXX unset
if [ -z "${GXX:-}" ] && command -v g++ >/dev/null 2>&1; then
  export GXX=g++
  export GCC=gcc
fi

# Conda-forge OpenFOAM packages place libPstream.so under $WM_PROJECT_DIR/lib/mpich-*
if [ -d "$WM_PROJECT_DIR/lib" ] && [ ! -d "$WM_PROJECT_DIR/platforms" ]; then
  MPICH_DIR="$(ls -d "$WM_PROJECT_DIR"/lib/mpich-* 2>/dev/null | head -1 || true)"
  if [ -n "$MPICH_DIR" ] && [ -f "$MPICH_DIR/libPstream.so" ]; then
    export FOAM_LIBBIN="$WM_PROJECT_DIR/lib"
    export FOAM_EXTRA_CXXFLAGS="${FOAM_EXTRA_CXXFLAGS:-} -L$MPICH_DIR -Wl,-rpath,$MPICH_DIR"
    export LIB_LIBS="${LIB_LIBS:-} -lPstream"
  fi
fi

if ! ls "$SRC"/platforms/tools/*/wmkdepend >/dev/null 2>&1 && [ ! -x "$SRC/wmake/platforms/linux64Gcc/wmkdepend" ] && ! command -v wmkdepend >/dev/null 2>&1; then
  if [ -d "$SRC/wmake/src" ]; then
    (cd "$SRC/wmake/src" && make >/dev/null)
  fi
fi
if [ ! -d "$SRC/src/finiteVolume/lnInclude" ]; then
  (cd "$SRC/src" && "$SRC/wmake/wmakeLnIncludeAll" >/dev/null)
fi

cd "$HERE/solver/interFoamGox"
rm -rf VoF/lnInclude Make/linux*
wmake
echo "built $FOAM_USER_APPBIN/interFoamGox"
