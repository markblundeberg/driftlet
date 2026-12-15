#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
root=$(cd ../.. && pwd)
export DRIFTLET_ROOT="${DRIFTLET_ROOT:-$root}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export PYTHONDONTWRITEBYTECODE=1
default_slot="$HOME/.cache/driftlet-claude/tools/slot.sh"
slot="${DRIFTLET_SLOT:-$default_slot}"
limited() {
  if [[ -x "$slot" ]]; then
    "$slot" "$@"
  else
    "$@"
  fi
}
if [[ "${1:-}" == --table ]]; then
  limited python3 table.py "${2:-results.json}"
  exit
fi
scratch_parent="${DRIFTLET_SCRATCH:-${TMPDIR:-/tmp}}"
scratch=$(mktemp -d "$scratch_parent/driftlet-second-solver.XXXXXXXX")
trap 'rm -rf "$scratch"' EXIT
export DRIFTLET_SOLVER_DATA="$scratch/materials.json"
limited node material-data.mjs "$DRIFTLET_ROOT" "$DRIFTLET_SOLVER_DATA"
limited node pages.mjs "$scratch/raw"
limited bash -c '
set -e
work=$1
python3 semiconductor_pages.py "$work/raw" "$work/ref"
python3 additional.py "$work/raw" "$work/ref"
python3 -c '"'"'import json,sys; from particle_fem import model; print(json.dumps(model(4,1e-8,1e-8)))'"'"' > "$work/ref/particle.json"
python3 audit.py "$work/raw" "$2" --reference-cache "$work/ref"
python3 table.py "$2"
' _ "$scratch" "${1:-results.json}"
