#!/usr/bin/env bash
# Build the MR-02 tracer solver interFoamGox (interFoam + passive GOX tracer Y_gox).
#
# Usage (OpenFOAM environment loaded first, or pass its bashrc):
#   source /usr/lib/openfoam/openfoam2312/etc/bashrc
#   bash build_solver.sh
#   bash build_solver.sh /path/to/openfoam/etc/bashrc
#
# Needs the OpenFOAM sources and wmake (a source build, or the openfoam.com package,
# which ships $WM_PROJECT_DIR/src and wmake). The Debian runtime package ships binaries
# only; on such a box point MR02_OF_SRC at an unpacked source tree of the SAME version.
# Output: solver/bin/interFoamGox (run_sweep.py adds solver/bin to PATH).
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ "${1:-}" != "" ]; then
  source "$1"
fi
if [ -z "${WM_PROJECT_DIR:-}" ]; then
  echo "OpenFOAM environment not loaded (WM_PROJECT_DIR unset)." >&2
  exit 2
fi
SRC="${MR02_OF_SRC:-$WM_PROJECT_DIR}"
if [ ! -d "$SRC/src/finiteVolume" ] || [ ! -d "$SRC/wmake" ]; then
  echo "OpenFOAM sources/wmake not found under $SRC. Set MR02_OF_SRC to a source tree of version ${WM_PROJECT_VERSION:-?}." >&2
  exit 2
fi
echo "OpenFOAM runtime: ${WM_PROJECT_VERSION:-unknown}; building against sources in $SRC"
export WM_PROJECT_DIR="$SRC"
export WM_DIR="$SRC/wmake"
source "$SRC/etc/bashrc" >/dev/null 2>&1 || true
export WM_PROJECT_DIR="$SRC"
if ! ls "$SRC"/platforms/tools/*/wmkdepend >/dev/null 2>&1; then
  (cd "$SRC/wmake/src" && make >/dev/null)
fi
if [ ! -d "$SRC/src/finiteVolume/lnInclude" ]; then
  (cd "$SRC/src" && "$SRC/wmake/wmakeLnIncludeAll" >/dev/null)
fi
export FOAM_USER_APPBIN="$HERE/solver/bin"
export FOAM_USER_LIBBIN="$HERE/solver/lib"
mkdir -p "$FOAM_USER_APPBIN" "$FOAM_USER_LIBBIN"
cd "$HERE/solver/interFoamGox"
rm -rf VoF/lnInclude Make/linux*
wmake
echo "built $FOAM_USER_APPBIN/interFoamGox"
