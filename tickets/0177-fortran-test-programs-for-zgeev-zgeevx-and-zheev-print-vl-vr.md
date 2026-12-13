---
id: 0177
title: Fortran test programs for zgeev, zgeevx and zheev print VL, VR and A as contiguous N x N from NMAX-leading arrays
status: open
area: tests
opened: 2026-12-12
---

## Problem

`test/fortran/test_zgeev.f90`, `test_zgeevx.f90` and `test_zheev.f90` declare their matrices with leading dimension NMAX = 4 and pass that leading dimension to the routine, but print the result with `print_array( name, X_r, 2*N*N )`. For N < NMAX that is the first 2·N·N doubles of an NMAX-leading array, not the N×N block: the columns run into the padding rows. Those `vl`, `vr` and `a` fixture fields are not the routine's output for those cases, so no test can assert them, and a test that did would be checking leftover memory. This is the complex twin of ticket 0119, which fixed dgeev and dgeevx.

## Evidence

- `test_zgeev.f90:34-95`: `call ZGEEV(..., A, NMAX, W, VL, NMAX, VR, NMAX, ...)`, printed with `print_array('VR', VR_r, 2*N*N)` for N = 1, 2, 3.
- `test_zgeevx.f90`: the same pattern. Found while adding fixture tests for ticket 0048 (2026-12-12): the n2_* and n3_scale_vr lines' VR/VL arrays hold values from outside the N×N block, including denormals. Their tests check eigenvector properties instead, so nothing fails.
- `test_zheev.f90:111-112`: N = 3 with LDA = NMAX, printed with `print_array('A', A_r, 2*N*N)`. The N = 4 cases are fine.
- `test_zsytrs.f90` and `test_zsytrf.f90` print all NMAX rows of `B(NMAX, nrhs)` but never set the rows past N, so `x` holds uninitialized memory there (about 6.4e-314). Their tests (ticket 0048, 2026-12-12) compare rows 0..N-1 only, and the zsytrf one copies the padding in to check it is left untouched.
- `test_dtrttf.f90` (the other direction): `roundtrip_N_L` declares `A(NMAX,NMAX)` with NMAX = 8 but passes LDA = N = 5, so DTRTTF reads the 8×8 storage as if it were 5-leading and ARF holds zeros where matrix values were intended. The routine's result on that memory is still valid, and the test (ticket 0048, 2026-12-13) rebuilds the same 64-element memory, but the case does not exercise the matrix it was written for.
- `test_zgebal`, `test_ztrsna`, `test_zheevr` and `test_zhpev` also print `2*N*N` but were not checked against their leading dimensions.

## Reproduce

```bash
grep -nE "NMAX|print_array\('(VL|VR|A)'" test/fortran/test_zgeev.f90 | head -20
```

## Direction

As in ticket 0119: print the N×N block and only rows 1..N of B (copy it to a contiguous array, or print column by column with leading dimension NMAX), regenerate the affected lines with `test/run_fortran.sh`, check the other `2*N*N` printers listed above, and have the tests assert the corrected fields.
