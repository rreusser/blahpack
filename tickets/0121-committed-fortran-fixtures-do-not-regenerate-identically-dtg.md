---
id: 0121
title: Committed Fortran fixtures do not regenerate identically: dtgexc signs, a dlarrf uninitialized read, 1e-16 drift
status: resolved
area: tests
opened: 2026-11-27
resolved: 2026-12-05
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

## Resolution

Branch `fixtures-no-fma`, 2026-12-05. Every fixture is rebuilt with Homebrew GCC 16.1.0 on macOS arm64, `-O2 -ffp-contract=off -march=armv8-a`.

- **A second fused instruction:** `-ffp-contract=off` was not enough. GCC's default `-mcpu=apple-m1` lets the vectorizer use FCMLA, a fused complex multiply-add, in 87 reference sources (all complex: the complex BLAS, zlarf1f, zlascl, ...). zgehrd, zhseqr, zlaqr0 and zlaqr4 failed against fixtures built that way; a hex trace of zgehd2 put the first difference in ZGERC. `test/run_fortran.sh` adds `-march=armv8-a` on arm64; with it the trace matches the JS bit for bit and those tests pass. `test/harness/LEARNINGS.md` has the entry.
- **Reproducible:** 900 of the 902 programs build (the other two: ticket 0144). Two full passes give byte-identical fixtures. A third, with `FORTRAN_EXTRA_FLAGS="-finit-real=snan -finit-integer=-77777 -finit-logical=true -finit-character=63"`, gives the same bytes too, so no fixture prints uninitialized memory. That check first found 25 programs that did: dgees, dgeev, dlaed2, dlahqr, dlapmr, dlapmt, dlaqps, dlaqr2, dlaqr3, dlarrk, dseupd and 14 complex ones (padding columns, unset outputs, dsaupd's unset `ipntr(8:10)`). Each now zeroes its arrays first; `test_dlasd7.f90` sets C and S; dlarrf needed nothing beyond the flags.
- **Fixtures changed:** 519 `.jsonl` files, almost all in the last digit or two.
- **Per-case JSON copies:** `bin/sync-fixtures.mjs` refreshes the numbers in `lib/<pkg>/<r>/test/fixtures/*.json` from the `.jsonl`, keeping the strings and keys a module mapped by hand, the file's layout, and the sign of -0. Before this branch 885 of 6,836 copies had drifted from their `.jsonl`, 117 by more than 1e-10 (the 3.12.1 port regenerated orm*, unm*, laqr* fixtures but not their copies). It updated 2,147 (and dorm2r gained `qr_factor.json`). `node bin/sync-fixtures.mjs --check` is now a CI step.
- **Tests:** all 24,568 pass. Two changed: dorm2r hard-coded a 3.12.0 QR factor of a rank-2 matrix and now reads the one the Fortran prints (case `qr_factor`); dlaqr4's 80×80 case compares its spectrum, because dnrm2's fast path (ticket 0133) flips a near-tied deflation order.
- **Faster regeneration:** `test/run_fortran.sh` caches the objects of the reference sources per compiler and flag set (`test/build/_cache/`), so a full `./test/generate_fixtures.sh` takes about 2 minutes instead of about 50; the cached build reproduced every fixture byte for byte. `generate_fixtures.sh` now runs in parallel and covers arpack, INSTALL and the BLAS `.f90` sources.

Not done: the fixtures do not record the compiler and flags, and CI does not regenerate them (it has no gfortran). The flags live in `test/run_fortran.sh`; the toolchain is named above.
