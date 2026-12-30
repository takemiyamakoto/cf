#!/bin/bash
# Relink the small QE 7.6 entry point with the original precompiled QE libraries.
# Needs the conda-forge macOS arm64 MPICH build and a compatible GNU Fortran.
set -euo pipefail
if [[ $# != 4 || $(uname -s) != Darwin || $(uname -m) != arm64 ]]; then
  echo 'Usage on Apple Silicon: build_pw_openblas.sh QE_PREFIX GFORTRAN PWSCF_F90 NEW_EXECUTABLE' >&2
  exit 2
fi
q=$(cd "$1" && pwd -P)
fc=$(command -v "$2")
entry=$3
output=$4
here=$(cd "$(dirname "$0")" && pwd -P)
if [[ -e $output || -L $output ]]; then echo 'Choose an unused output path' >&2; exit 2; fi
hash=$(shasum -a 256 "$entry" | cut -d ' ' -f 1)
if [[ $hash != d9ddc6d5b38a931a4501887bd8fac2691616cd6ecc3d12fbef4aa524f15b689b ]]; then
  echo 'Expected upstream PW/src/pwscf.f90 at qe-7.6' >&2
  exit 2
fi
work=$(mktemp -d "$(dirname "$output")/.qe-build.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
SDKROOT=$(xcrun --show-sdk-path)
export SDKROOT
inc=("-I$q/include")
for dir in "$q"/include/qe/*; do inc+=("-I$dir"); done
blas=("$q/lib/libopenblas.0.dylib" "-Wl,-rpath,$q/lib")
clang -std=c11 -O2 "$here/blas_flags.c" "${blas[@]}" -o "$work/test"
"$work/test"
# Keep optimized matrix products but use strict complex triangular solves.
# Also link their LAPACK callers here so a library-internal call cannot
# silently dispatch back to the optimized triangular routines.
reference=()
while read -r digest name; do
  case "$name" in
    ztrsm.f|ztrsv.f) folder=BLAS/SRC ;;
    zhegs2.f|zhegst.f|zhegv.f|zhegvx.f|zpotf2.f|zpotrf.f|zpotrf2.f) folder=SRC ;;
    *) echo "Unexpected source filename" >&2; exit 2 ;;
  esac
  if [[ -n ${CF_LAPACK_SOURCES:-} ]]; then
    cp "$CF_LAPACK_SOURCES/$name" "$work/$name"
  else
    curl --fail --location --silent --show-error --retry 2 \
      "https://raw.githubusercontent.com/Reference-LAPACK/lapack/v3.12.1/$folder/$name" \
      -o "$work/$name"
  fi
  [[ $(shasum -a 256 "$work/$name" | cut -d ' ' -f 1) == "$digest" ]] || exit 2
  "$fc" -O2 -fno-fast-math -ffp-contract=off -S "$work/$name" -o "$work/$name.s"
  clang -c "$work/$name.s" -o "$work/$name.o"
  reference+=("$work/$name.o")
done < "$here/reference_lapack.sha256"
[[ ${#reference[@]} == 9 ]] || exit 2
# Identify the library in each log. Check status before QE prints JOB DONE.
awk '/^  CALL mp_startup/ {print "  CALL cf_blas_start()"}
     /^  CALL stop_run/ {print "  CALL cf_blas_check()"}
     {print}' "$entry" > "$work/entry.f90"
"$fc" -O2 -fno-fast-math "${inc[@]}" -S "$work/entry.f90" -o "$work/entry.s"
clang -c "$work/entry.s" -o "$work/entry.o"
clang -std=c11 -O2 -Wall -Wextra -c "$here/qe_flags.c" -o "$work/flags.o"
clang "$work/entry.o" "$work/flags.o" "${reference[@]}" -L"$q/lib" \
  -lqe_pw -lqe_kssolver_cg -lqe_kssolver_davidson -lqe_kssolver_davidsonrci \
  -lqe_kssolver_dense -lqe_kssolver_direct -lqe_kssolver_paro -lqe_kssolver_rmmdiis \
  -lqe_dftd3 -lqe_modules -lqe_modules_c -lqe_libbeef -lqe_lax -lqe_xml -lqe_xclib \
  -lqe_upflib -lqe_fftx -lqe_fftx_c -lqe_devxlib -lqe_device_lapack -lqe_utilx \
  -lqe_utilx_c -lmbd -lhdf5_fortran -lelpa -lscalapack -lfftw3 -lfftw3_omp \
  -lmpifort -lomp -lgfortran "${blas[@]}" -o "$work/pw.x"
otool -L "$work/pw.x" > "$work/links"
grep -F 'libopenblas.0.dylib' "$work/links"
if grep -q 'Accelerate.framework' "$work/links"; then exit 1; fi
ln "$work/pw.x" "$output"
