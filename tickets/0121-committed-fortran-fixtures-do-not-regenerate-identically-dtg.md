---
id: 0121
title: Committed Fortran fixtures do not regenerate identically: dtgexc signs, a dlarrf uninitialized read, 1e-16 drift
status: open
area: tests
opened: 2026-11-27
---

## Problem

Regenerating a committed fixture with `test/run_fortran.sh` on the current Linux toolchain does not always reproduce it. A fixture that does not regenerate cannot be trusted as the reference, and an uninitialized read makes the test program's output depend on memory contents.

## Evidence

Found while triaging value mutants (ticket 0110), 2026-11-27:

- **dtgexc:** two cases differ in sign.
  Regenerating test/fixtures/dtgexc.jsonl with `test/run_fortran.sh lapack dtgexc` on Linux x86-64 gfortran gives Q and Z with two columns of the opposite sign (and A and B correspondingly) in these two cases. Every other case agrees to 2e-15. The JS output matches the Linux regeneration, and a direct DTGEX2 call sequence reproduces it, so the committed lines came from a platform whose rounding picks the other sign (probably macOS/arm64 with FMA contraction). The ticket-0110 tests compare magnitudes for these two cases. Decide whether to regenerate fixtures on one canonical platform, or to flag sign-ambiguous cases in the fixture.
- **dlarrf:** recompiling `test/fortran/test_dlarrf.f90` changed the last digit of the existing case `tridiag_5x5_subset_cluster`, so the test program reads something uninitialized. The original line was kept.
- **dgsvj0, zgsvj0:** regenerating the five original lines differs by about 1e-16, presumably a different compiler build than the one that produced them.

### 2026-12-04 (ticket 0136 fixtures)

- Regenerating `test/fixtures/dtgex2.jsonl`, `dorbdb5.jsonl` and `dorbdb6.jsonl` with the current gfortran changes some committed lines in the last one or two digits (e.g. dtgex2 `swap_1x1_no_qz` A(1,2)). Only new lines were appended.
- `test/fortran/test_dlasd7.f90` test 1 prints C and S without setting them first; the new cases set C = S = 0 before each call.

### 2026-12-04 (LAPACK 3.12.1 migration, ticket 0137): FMA contraction

- **Cause of the dtgexc signs:** on macOS arm64, gfortran `-O2` contracts `a*b+c` into fused multiply-add by default; the JS never fuses. With the 3.12.1 fixtures built that way, dtgexc failed 24 tests and dgeevx 22. Logging every dgetc2 call in a Fortran driver and in the JS: the pivots agree in every call, but the inputs of the second call already differ by 3-13 ulp with FMA, and the ill-conditioned swaps turn that into other column signs. Rebuilt with `-ffp-contract=off`, the Fortran log and the final A match the JS in every bit, and both test files pass. Relinking with one FMA-compiled object at a time: dgemm, dger, dgemv, daxpy, drot and dgesc2 each move the result on their own.
- **Done:** `test/run_fortran.sh` now compiles with `-ffp-contract=off` (one canonical arithmetic, matching x86-64 and the JS). The 209 fixtures the 3.12.1 branch regenerated were rebuilt with it; all their module tests pass. `test_dgeevx.f90` printed the uninitialized padding of VL, VR and ACOPY (NMAX columns at leading dimension N); it now zeroes every array first.
- **Still open:** the other committed fixtures were built before the flag, most likely with FMA on arm64. Without FMA, `dgbtrf.jsonl` now regenerates byte for byte, but these still do not (lines differing): dgemlqt 15, dgemqrt 15, dgsvj0 4, zgsvj0 77, dlaed2 2, dtgex2 8, dlaqr3 2, dlarrf 1, dorbdb5 1, dorbdb6 2. Their module tests pass against either version; the committed lines were kept. dlaqr3 `50x50_window_40` differs by Schur-vector signs. Regenerating every fixture with the flag, and initializing every printed array, remains.

## Reproduce

```bash
bash test/run_fortran.sh lapack dlarrf && git diff --stat test/fixtures/dlarrf.jsonl
```

## Direction

Initialize every array the test programs print; record the compiler and flags with each fixture file; regenerate in CI and compare.
