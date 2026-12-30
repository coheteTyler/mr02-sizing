#!/usr/bin/env bash
# Single unattended, resumable, fire-and-forget overnight runner for MR-02 CFD (A -> C -> B).
# Invoked from repo root by the watcher on computadora:
#   bash sizing/cfd/sweep/overnight.sh
# Quick verification mode (tiny meshes, 0.04 ms, -np 4):
#   bash sizing/cfd/sweep/overnight.sh --quick

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
SWEEP_DIR="$REPO_ROOT/sizing/cfd/sweep"
OUT_DIR="${MR02_OVERNIGHT_OUT:-$REPO_ROOT/sizing/cfd/runs/overnight}"
NP="${MR02_NP:-14}"
QUICK_FLAG=""
EXTRA_ARGS=()

for arg in "$@"; do
  case "$arg" in
    --quick)
      QUICK_FLAG="--quick"
      OUT_DIR="${MR02_OVERNIGHT_OUT:-$REPO_ROOT/sizing/cfd/runs/overnight_quick}"
      NP="${MR02_NP:-4}"
      ;;
    *)
      EXTRA_ARGS+=("$arg")
      ;;
  esac
done

mkdir -p "$OUT_DIR"
LOG_FILE="$OUT_DIR/overnight_bootstrap.log"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "=== MR-02 Overnight CFD Sweep ($(date -Is)) ==="
echo "Repo: $REPO_ROOT"
echo "Out:  $OUT_DIR | NP: $NP | Quick: ${QUICK_FLAG:-no}"

# 1. OpenFOAM v2412 (matches box compressible smoke run; official ESI package on computadora)
OF_BASHRC="${MR02_OF_BASHRC:-}"
if [ -z "$OF_BASHRC" ]; then
  if [ -f "/usr/lib/openfoam/openfoam2412/etc/bashrc" ]; then
    OF_BASHRC="/usr/lib/openfoam/openfoam2412/etc/bashrc"
  elif [ -f "/workspace/.of2412/etc/bashrc" ]; then
    OF_BASHRC="/workspace/.of2412/etc/bashrc"
  else
    echo "FATAL: OpenFOAM v2412 bashrc not found (/usr/lib/openfoam/openfoam2412/etc/bashrc). Set MR02_OF_BASHRC." >&2
    exit 2
  fi
fi
echo "OpenFOAM v2412 bashrc: $OF_BASHRC"
# shellcheck disable=SC1090
source "$OF_BASHRC" || true
set -eo pipefail

# 2. Python environment (use system python3 if numpy+scipy+yaml present, else create repo venv)
PY="${MR02_PYTHON:-}"
if [ -z "$PY" ]; then
  if python3 -c "import numpy, scipy, yaml" >/dev/null 2>&1; then
    PY="$(command -v python3)"
  elif [ -x "/workspace/mr02venv/bin/python" ]; then
    PY="/workspace/mr02venv/bin/python"
  else
    VENV="$REPO_ROOT/.venv_overnight"
    echo "Creating Python venv at $VENV..."
    python3 -m venv "$VENV"
    "$VENV/bin/pip" install --quiet --upgrade pip
    "$VENV/bin/pip" install --quiet numpy scipy pyyaml matplotlib
    "$VENV/bin/pip" install --quiet imageio-ffmpeg || echo "Note: imageio-ffmpeg install skipped; frames-only fallback active"
    PY="$VENV/bin/python"
  fi
fi
if ! "$PY" -c "import numpy, scipy" >/dev/null 2>&1; then
  echo "FATAL: Python ($PY) missing numpy/scipy." >&2
  exit 2
fi
echo "Python: $PY"

# 3. Build interFoamGox if missing
if [ ! -x "$SWEEP_DIR/solver/bin/interFoamGox" ]; then
  echo "Building interFoamGox..."
  bash "$SWEEP_DIR/build_solver.sh" "$OF_BASHRC"
fi

# 4. Run A -> C -> B sweep (independent cases, resumable, writes SWEEP_DONE + exports results)
export MR02_REPO="$REPO_ROOT"
"$PY" "$SWEEP_DIR/run_overnight.py"   --out "$OUT_DIR"   --np "$NP"   --of-source "source $OF_BASHRC"   $QUICK_FLAG   "${EXTRA_ARGS[@]}"

echo "=== MR-02 Overnight CFD Sweep finished ($(date -Is)) ==="
