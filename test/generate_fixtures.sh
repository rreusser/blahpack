#!/bin/bash
set -euo pipefail

# Regenerate the Fortran fixtures (test/fixtures/<routine>.jsonl) from every
# test program, several at a time.
#
# Usage: ./test/generate_fixtures.sh [-j <jobs>] [routine ...]
#   -j  parallel builds (default: the number of CPUs)
#   With routine names, only those programs are run.
#
# The package of each program comes from where its source lives: the reference
# BLAS (BLAS/SRC) → blas, LAPACK (SRC, INSTALL) → lapack, arpack-ng (SRC,
# EXAMPLES/BAND) → arpack. A program with no source of its own (a driver such
# as test_zggev_steps.f90) is lapack when it has a deps_<name>.txt.
# Per-case JSON copies under lib/ are not updated: run
# `node bin/sync-fixtures.mjs` afterwards (ticket 0121).

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
REF_VERSION=$(sed -n 's/.*"lapack": *"\([^"]*\)".*/\1/p' "$ROOT_DIR/data/reference.json")
REF_DIR="$ROOT_DIR/data/lapack-${REF_VERSION}"
ARPACK_DIR="$ROOT_DIR/data/arpack-ng-3.9.1"

JOBS=$(sysctl -n hw.ncpu 2>/dev/null || nproc 2>/dev/null || echo 4)
if [ "${1:-}" = "-j" ]; then
  JOBS="$2"; shift 2
fi

package_of() {
  local r="$1"
  if [ -f "$REF_DIR/BLAS/SRC/$r.f" ] || [ -f "$REF_DIR/BLAS/SRC/$r.f90" ]; then
    echo blas
  elif compgen -G "$REF_DIR/SRC/$r.[fF]*" > /dev/null || compgen -G "$REF_DIR/INSTALL/$r.f*" > /dev/null; then
    echo lapack
  elif [ -f "$ARPACK_DIR/SRC/$r.f" ] || [ -f "$ARPACK_DIR/EXAMPLES/BAND/$r.f" ]; then
    echo arpack
  elif [ -f "$SCRIPT_DIR/fortran/deps_$r.txt" ]; then
    echo lapack
  fi
}

if [ $# -gt 0 ]; then
  ROUTINES=("$@")
else
  ROUTINES=()
  for test_file in "$SCRIPT_DIR"/fortran/test_*.f90; do
    r=$(basename "$test_file" .f90)
    r="${r#test_}"
    [ "$r" = "utils" ] && continue
    ROUTINES+=("$r")
  done
fi

LIST=$(mktemp)
trap 'rm -f "$LIST"' EXIT
for r in "${ROUTINES[@]}"; do
  p=$(package_of "$r")
  if [ -z "$p" ]; then
    echo "SKIP: $r (no reference source or deps file)" >&2
    continue
  fi
  echo "$p $r" >> "$LIST"
done

# Each job prints "OK <routine>" or "FAIL <routine>" followed by its log.
RESULTS=$(xargs -P "$JOBS" -L 1 bash -c '
  log=$("$0" "$1" "$2" 2>&1) && echo "OK $2" || { echo "FAIL $2"; echo "$log" | tail -20 | sed "s/^/  /"; }
' "$SCRIPT_DIR/run_fortran.sh" < "$LIST")

echo "$RESULTS" | grep -v '^OK ' || true
echo ""
echo "=== Fixture Generation Summary ==="
echo "Passed: $(echo "$RESULTS" | grep -c '^OK ' || true)"
echo "Failed: $(echo "$RESULTS" | grep -c '^FAIL ' || true)"
echo "$RESULTS" | grep -q '^FAIL ' && exit 1 || exit 0
