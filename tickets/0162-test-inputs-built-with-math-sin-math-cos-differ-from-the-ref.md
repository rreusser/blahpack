---
id: 0162
title: Test inputs built with Math.sin/Math.cos differ from the reference's libm, so their fixture comparisons keep a tolerance
status: open
area: general
opened: 2026-12-08
---

## Problem

Many Fortran test programs build their inputs with `SIN`/`COS` (gfortran
calls this machine's libm), and the JS tests rebuild the same inputs with
`Math.sin`/`Math.cos` (V8's fdlibm port). The two differ in the last bit for
some arguments, so the JS runs a slightly different input from the one that
made the fixture, and the comparison has to keep a tolerance even where the
routine itself matches the reference bit for bit.

## Evidence

Found in the 0133 test sweep (2026-12-08, branch `tighten-0133`):
- dlasyf_rk, dlasyf_rook, zsytrf_rk: `Math.sin` differs from gfortran's SIN in
  79 of the 1600 entries of the 40x40 pivoting matrix; with the Fortran's
  inputs fed in, all three match their fixtures bit for bit in both modes.
- zgsvj0 (`vec_10x9_block`: 11 of 90 inputs differ), zgsvj1
  (`vec_14x14_block`, `novec_n1_eq_n`, `novec_zero_column_fast_rotation`).
- Worked around with small per-test tables of the reference's values
  (`LIBM_SIN`/`LIBM_COS`): zgebrd, dgemqrt, zgemlqt, ztpmqrt.
- 167 LAPACK test files call `Math.sin`/`Math.cos`; how many build fixture
  inputs with them is unknown.

## Reproduce

```bash
node -e 'for(let k=1;k<=40;k++) console.log(k, Math.sin(k), Math.cos(k))'
# compare with a gfortran program printing SIN(DBLE(K)), COS(DBLE(K)) with ES25.17
```

## Done when

A shared test helper gives the reference libm's sin/cos for the arguments the
Fortran tests use (a generated table, or a correctly rounded implementation if
the reference libm is correctly rounded on those arguments), the per-test
tables use it, and the remaining tolerances listed above become exact.
