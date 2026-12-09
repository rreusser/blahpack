#!/bin/bash
set -euo pipefail

# Usage: ./test/run_fortran.sh <package> <routine> [--source <file>] [--output <file>]
# Example: ./test/run_fortran.sh blas daxpy
#          ./test/run_fortran.sh lapack dpotf2
#          ./test/run_fortran.sh lapack dpotf2 --source pipeline/dpotf2/step1.f

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"

# The reference release (data/reference.json; ticket 0137): LAPACK under SRC/
# and INSTALL/, the reference BLAS of the same release under BLAS/SRC/.
REF_VERSION=$(sed -n 's/.*"lapack": *"\([^"]*\)".*/\1/p' "$ROOT_DIR/data/reference.json")
REF_DIR="$ROOT_DIR/data/lapack-${REF_VERSION}"

PACKAGE="$1"; shift
ROUTINE="$1"; shift

SOURCE_OVERRIDE=""
OUTPUT_OVERRIDE=""
while [[ $# -gt 0 ]]; do
  case $1 in
    --source) SOURCE_OVERRIDE="$2"; shift 2 ;;
    --output) OUTPUT_OVERRIDE="$2"; shift 2 ;;
    *) echo "Unknown option: $1" >&2; exit 1 ;;
  esac
done

TEST_SRC="$SCRIPT_DIR/fortran/test_${ROUTINE}.f90"
UTILS_SRC="$SCRIPT_DIR/fortran/test_utils.f90"
FIXTURE_OUT="${OUTPUT_OVERRIDE:-$SCRIPT_DIR/fixtures/${ROUTINE}.jsonl}"
# Per-routine build directory so parallel fixture builds don't clobber each
# other's object files or Fortran `.mod` module files (la_constants, la_xisnan).
BUILD_DIR="$SCRIPT_DIR/build/${ROUTINE}"

mkdir -p "$BUILD_DIR" "$(dirname "$FIXTURE_OUT")"

if [ ! -f "$TEST_SRC" ]; then
  echo "Error: Test source not found: $TEST_SRC" >&2
  exit 1
fi

# Determine the original source file for this routine
if [ "$PACKAGE" = "blas" ]; then
  ORIGINAL_SOURCE="$REF_DIR/BLAS/SRC/${ROUTINE}.f"
elif [ "$PACKAGE" = "lapack" ]; then
  ORIGINAL_SOURCE="$REF_DIR/SRC/${ROUTINE}.f"
elif [ "$PACKAGE" = "arpack" ]; then
  ORIGINAL_SOURCE="$ROOT_DIR/data/arpack-ng-3.9.1/SRC/${ROUTINE}.f"
  # dsband and the other example drivers live under EXAMPLES/BAND.
  [ -f "$ORIGINAL_SOURCE" ] || ORIGINAL_SOURCE="$ROOT_DIR/data/arpack-ng-3.9.1/EXAMPLES/BAND/${ROUTINE}.f"
else
  echo "Error: Unknown package '$PACKAGE'. Use 'blas', 'lapack', or 'arpack'." >&2
  exit 1
fi

# Extra include dirs (ARPACK routines include debug.h / stat.h).
INCLUDES=()
[ "$PACKAGE" = "arpack" ] && INCLUDES=("-I" "$ROOT_DIR/data/arpack-ng-3.9.1")

# Collect Fortran source files needed for linking. LAPACK's Fortran modules
# (la_constants, la_xisnan) come first: every source goes to one gfortran
# call, and a source that USEs a module must follow it. They are compiled
# whether or not deps_<routine>.txt lists them (listed entries are skipped).
LA_MODULES=()
if [ "$PACKAGE" != "blas" ]; then
  LA_MODULES=("$REF_DIR/SRC/la_constants.f90" "$REF_DIR/SRC/la_xisnan.F90")
fi
SOURCES=(${LA_MODULES[@]+"${LA_MODULES[@]}"} "$UTILS_SRC" "$TEST_SRC")

if [ "$PACKAGE" = "blas" ]; then
  BLAS_DIR="$REF_DIR/BLAS/SRC"
  for f in "$BLAS_DIR"/*.f "$BLAS_DIR"/*.f90; do
    [ ! -f "$f" ] && continue
    # If source override, skip the original file for this routine
    base=$(basename "$f" .f)
    base=$(basename "$base" .f90)
    if [ -n "$SOURCE_OVERRIDE" ] && [ "$base" = "$ROUTINE" ]; then
      continue
    fi
    SOURCES+=("$f")
  done
elif [ "$PACKAGE" = "lapack" ]; then
  BLAS_DIR="$REF_DIR/BLAS/SRC"
  LAPACK_DIR="$REF_DIR/SRC"
  # A test program that defines its own XERBLA (one that returns instead of
  # STOPping, to record a negative INFO) replaces the reference one.
  OWN_XERBLA=0
  grep -qiE '^[[:space:]]*subroutine[[:space:]]+xerbla[[:space:]]*\(' "$TEST_SRC" && OWN_XERBLA=1
  for f in "$BLAS_DIR"/*.f; do
    [ $OWN_XERBLA = 1 ] && [ "$(basename "$f")" = "xerbla.f" ] && continue
    SOURCES+=("$f")
  done
  # Only link specific LAPACK dependencies (not all of LAPACK, which has
  # .f90 module issues). The test program defines LAPACK_DEPS if needed.
  DEPS_FILE="$SCRIPT_DIR/fortran/deps_${ROUTINE}.txt"
  if [ -f "$DEPS_FILE" ]; then
    while IFS= read -r dep; do
      dep=$(echo "$dep" | xargs)  # trim whitespace
      [ -z "$dep" ] && continue
      [[ "$dep" == \#* ]] && continue
      [ "$dep" = "la_constants" ] || [ "$dep" = "la_xisnan" ] && continue
      DEP_FILE="$LAPACK_DIR/${dep}.f"
      if [ -n "$SOURCE_OVERRIDE" ] && [ "$dep" = "$ROUTINE" ]; then
        continue
      fi
      if [ -f "$DEP_FILE" ]; then
        SOURCES+=("$DEP_FILE")
      else
        # Try .f90 extension
        DEP_FILE_F90="$LAPACK_DIR/${dep}.f90"
        if [ -f "$DEP_FILE_F90" ]; then
          SOURCES+=("$DEP_FILE_F90")
        else
          # Try .F extension (preprocessed fixed-form Fortran)
          DEP_FILE_F_UPPER="$LAPACK_DIR/${dep}.F"
          if [ -f "$DEP_FILE_F_UPPER" ]; then
            SOURCES+=("$DEP_FILE_F_UPPER")
          else
            # Try .F90 extension (preprocessed Fortran)
            DEP_FILE_F90U="$LAPACK_DIR/${dep}.F90"
            if [ -f "$DEP_FILE_F90U" ]; then
              SOURCES+=("$DEP_FILE_F90U")
            else
              # Also check INSTALL directory (e.g. dlamch)
              INSTALL_FILE="$REF_DIR/INSTALL/${dep}.f"
              if [ -f "$INSTALL_FILE" ]; then
                SOURCES+=("$INSTALL_FILE")
              else
                echo "Warning: dependency $dep not found at $DEP_FILE" >&2
              fi
            fi
          fi
        fi
      fi
    done < "$DEPS_FILE"
  else
    echo "Warning: No deps file ($DEPS_FILE). Only linking BLAS." >&2
  fi
  for f in "$BLAS_DIR"/*.f90; do
    [ -f "$f" ] && SOURCES+=("$f")
  done
elif [ "$PACKAGE" = "arpack" ]; then
  # ARPACK routines call BLAS, LAPACK, other ARPACK routines, and ARPACK
  # UTIL helpers (arscnd, dvout, ...). Link all of BLAS, then resolve each
  # dependency in deps_<routine>.txt against arpack SRC/UTIL, then lapack
  # SRC/INSTALL. deps_<routine>.txt lists every non-BLAS routine needed.
  BLAS_DIR="$REF_DIR/BLAS/SRC"
  ARPACK_SRC="$ROOT_DIR/data/arpack-ng-3.9.1/SRC"
  ARPACK_UTIL="$ROOT_DIR/data/arpack-ng-3.9.1/UTIL"
  LAPACK_DIR="$REF_DIR/SRC"
  LAPACK_INSTALL="$REF_DIR/INSTALL"
  for f in "$BLAS_DIR"/*.f "$BLAS_DIR"/*.f90; do
    [ -f "$f" ] && SOURCES+=("$f")
  done
  # The routine under test itself (unless replaced by a --source override).
  [ -z "$SOURCE_OVERRIDE" ] && SOURCES+=("$ORIGINAL_SOURCE")
  DEPS_FILE="$SCRIPT_DIR/fortran/deps_${ROUTINE}.txt"
  if [ -f "$DEPS_FILE" ]; then
    while IFS= read -r dep; do
      dep=$(echo "$dep" | xargs)
      [ -z "$dep" ] && continue
      [[ "$dep" == \#* ]] && continue
      [ "$dep" = "la_constants" ] || [ "$dep" = "la_xisnan" ] && continue
      if [ "$dep" = "$ROUTINE" ]; then
        continue  # already added as ORIGINAL_SOURCE (or via --source)
      fi
      DEP_FILE=""
      for cand in "$ARPACK_SRC/${dep}.f" "$ARPACK_UTIL/${dep}.f" "$LAPACK_DIR/${dep}.f" "$LAPACK_DIR/${dep}.f90" "$LAPACK_DIR/${dep}.F90" "$LAPACK_DIR/${dep}.F" "$LAPACK_INSTALL/${dep}.f"; do
        [ -f "$cand" ] && { DEP_FILE="$cand"; break; }
      done
      if [ -n "$DEP_FILE" ]; then
        SOURCES+=("$DEP_FILE")
      else
        echo "Warning: dependency $dep not found for $ROUTINE" >&2
      fi
    done < "$DEPS_FILE"
  else
    echo "Warning: No deps file ($DEPS_FILE). Only linking BLAS." >&2
  fi
fi

# Add source override if provided
if [ -n "$SOURCE_OVERRIDE" ]; then
  if [ ! -f "$SOURCE_OVERRIDE" ]; then
    echo "Error: Source override not found: $SOURCE_OVERRIDE" >&2
    exit 1
  fi
  SOURCES+=("$SOURCE_OVERRIDE")
  echo "Using source override: $SOURCE_OVERRIDE" >&2
fi

BINARY="$BUILD_DIR/test_${ROUTINE}"

# No fused multiply-add, so the fixtures match x86-64 and the JS (which never
# fuses) bit for bit (ticket 0121):
# - -ffp-contract=off: gfortran contracts a*b+c by default where the CPU has
#   FMA (arm64).
# - -march=armv8-a on arm64: Homebrew GCC defaults to -mcpu=apple-m1, and its
#   vectorizer turns the complex multiply-accumulate of the complex BLAS
#   (zgerc, zgemv, zgemm, ...) into FCMLA, a fused complex multiply-add that
#   -ffp-contract=off does not stop. Armv8.0 has no FCMLA.
# FORTRAN_EXTRA_FLAGS adds flags, e.g. -finit-real=snan to find a program that
# prints uninitialized memory.
ARCH_FLAGS=()
case "$(uname -m)" in
  arm64|aarch64) ARCH_FLAGS=("-march=armv8-a") ;;
esac
# shellcheck disable=SC2206
FFLAGS=(-O2 -ffp-contract=off ${ARCH_FLAGS[@]+"${ARCH_FLAGS[@]}"} ${FORTRAN_EXTRA_FLAGS:-} -cpp -ffixed-line-length-none ${INCLUDES[@]+"${INCLUDES[@]}"})

# Object cache for the reference sources (everything under data/). Every
# program links most of the same BLAS and LAPACK files, so each is compiled
# once per compiler and flag set instead of once per program. gfortran does
# no cross-file optimization without -flto, so the objects are the ones a
# single gfortran call would make (FORTRAN_NO_CACHE=1 compiles everything in
# one call, as before). Test programs, test_utils and --source overrides are
# always compiled fresh. An object is rebuilt when its source is newer.
CACHE_KEY=$( { gfortran --version | head -1; uname -m; printf '%s\n' "${FFLAGS[@]}"; } | cksum | tr -s ' ' '-' )
CACHE_DIR="$SCRIPT_DIR/build/_cache/$CACHE_KEY"
DATA_DIR="$ROOT_DIR/data/"

compile_cached() {
  # $1 = source; sets CACHED_OBJ. Callers check the status: errexit does not
  # apply inside a function called from a condition.
  local src="$1" rel obj tmp
  rel="${src#"$DATA_DIR"}"
  obj="$CACHE_DIR/obj/${rel//\//__}.o"
  if [ ! -f "$obj" ] || [ "$src" -nt "$obj" ]; then
    tmp="$obj.$$.tmp"
    gfortran "${FFLAGS[@]}" -I "$CACHE_DIR/mod" -J "$BUILD_DIR" -c -o "$tmp" "$src" >&2 || { rm -f "$tmp"; return 1; }
    mv -f "$tmp" "$obj" || return 1
  fi
  CACHED_OBJ="$obj"
}

FRESH=()
OBJECTS=()
if [ -n "${FORTRAN_NO_CACHE:-}" ]; then
  FRESH=("${SOURCES[@]}")
else
  mkdir -p "$CACHE_DIR/obj" "$CACHE_DIR/mod"
  # LAPACK's Fortran modules: built once under a lock, since their .mod files
  # are shared by every later compile.
  if [ ${#LA_MODULES[@]} -gt 0 ] && [ ! -f "$CACHE_DIR/mod/.done" ]; then
    until mkdir "$CACHE_DIR/mod.lock" 2>/dev/null; do sleep 0.2; done
    trap 'rmdir "$CACHE_DIR/mod.lock" 2>/dev/null' EXIT
    if [ ! -f "$CACHE_DIR/mod/.done" ]; then
      for m in "${LA_MODULES[@]}"; do
        rel="${m#"$DATA_DIR"}"
        gfortran "${FFLAGS[@]}" -J "$CACHE_DIR/mod" -c -o "$CACHE_DIR/obj/${rel//\//__}.o" "$m" >&2
      done
      touch "$CACHE_DIR/mod/.done"
    fi
    rmdir "$CACHE_DIR/mod.lock"
    trap - EXIT
  fi
  for src in "${SOURCES[@]}"; do
    case "$src" in
      "$DATA_DIR"*)
        is_module=0
        for m in ${LA_MODULES[@]+"${LA_MODULES[@]}"}; do [ "$src" = "$m" ] && is_module=1; done
        if [ $is_module = 1 ]; then
          rel="${src#"$DATA_DIR"}"
          OBJECTS+=("$CACHE_DIR/obj/${rel//\//__}.o")
        else
          compile_cached "$src" || { echo "Error: failed to compile $src" >&2; exit 1; }
          OBJECTS+=("$CACHED_OBJ")
        fi
        ;;
      *) FRESH+=("$src") ;;
    esac
  done
fi

echo "Compiling test_${ROUTINE}..." >&2
# -J writes (and searches for) Fortran .mod files in the per-routine build
# directory, keeping parallel builds isolated; -I finds the cached LAPACK modules.
gfortran "${FFLAGS[@]}" -J "$BUILD_DIR" -I "$CACHE_DIR/mod" -o "$BINARY" "${FRESH[@]}" ${OBJECTS[@]+"${OBJECTS[@]}"} 2>&1 >&2

echo "Running test_${ROUTINE}..." >&2
"$BINARY" > "$FIXTURE_OUT"

echo "Fixture written to $FIXTURE_OUT" >&2
echo "Lines: $(wc -l < "$FIXTURE_OUT")" >&2
