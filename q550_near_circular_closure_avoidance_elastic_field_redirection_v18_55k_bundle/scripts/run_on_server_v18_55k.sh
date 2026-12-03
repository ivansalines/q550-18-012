#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${PYTHON_BIN:-python3.13}"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
case "${1:---require-parent}" in
 --preflight)
    "$PY" "$ROOT/scripts/verify_manifest_v18_55k.py"
    "$PY" "$ROOT/scripts/run_audit_v18_55k.py" --smoke
    ;;
 --require-parent)
    mkdir -p "$ROOT/results"
    "$PY" "$ROOT/scripts/verify_manifest_v18_55k.py"
    "$PY" "$ROOT/scripts/run_audit_v18_55k.py"
    "$PY" "$ROOT/scripts/package_sendback_v18_55k.py"
    "$PY" "$ROOT/scripts/verify_manifest_v18_55k.py" --with-outputs
    ;;
 *) echo 'Usage: run_on_server_v18_55k.sh --preflight|--require-parent' >&2;exit 2;;
esac
