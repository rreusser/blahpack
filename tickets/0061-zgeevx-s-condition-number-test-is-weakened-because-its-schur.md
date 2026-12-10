---
id: 0061
title: zgeevx's condition-number test is weakened because its Schur form is said to differ from the reference
status: resolved
area: base
opened: 2026-11-22
resolved: 2026-12-10
---

## Problem

`zgeevx`'s `sense = 'both'` test compares only eigenvalues and checks that RCONDE/RCONDV are finite and positive. Its comment explains that "the Schur form from zhseqr can differ from Fortran's by an off-diagonal rotation, so condition numbers are not bitwise comparable". Under CONVENTIONS T1, the JS must reproduce the reference fixtures, and only non-unique outputs may be compared through invariants. A Schur form with a given eigenvalue order is unique up to diagonal phases, not an arbitrary rotation. So the comment more likely describes a deviation in `zhseqr` (or its callees) from the reference, and the test was weakened around it.

## Evidence

- `lib/lapack/base/zgeevx/test/test.ndarray.js`, test "N=3 sense=both with balance=both — basic validity" (around line 321).
- Found by the code-comment check for ticket 0055 (2026-11-22). Not yet investigated: compare the JS Schur form and the condition numbers with the Fortran fixture for this input.

## Reproduce

```bash
grep -n "can differ" lib/lapack/base/zgeevx/test/test.ndarray.js
```

## Resolution

Branch zgeevx-0061. Not a translation bug, and the Schur form is not rotated: on the test's input (n3_sense_b, BALANC = SENSE = 'B'), the JS Schur form T, VL, VR, W, SCALE and RCONDV match gfortran bit for bit, shown by a new fixture case n3_sense_b_bits that prints every output's IEEE bits. RCONDE(3) is one ulp off in the default mode only: bisected with hex dumps of the reference and the JS at the ZTRSNA call (VL, VR, T identical) to ZTRSNA's DZNRM2 of the unnormalized right eigenvector, where dznrm2's four-accumulator sum (a considered divergence, CONVENTIONS X8, ticket 0133) gives 0x3FEF3CD0AEC2D7D2 against the reference's ...D7D1. With the reference-order dznrm2 (npm run test:exact) every output matches bit for bit. The weakened 'basic validity' test is replaced by one that compares every output with n3_sense_b_bits: bit for bit in the exact mode, within 4 eps relative otherwise. It must pass the Fortran program's LWORK (400): with the minimum WORK, ztrevc3 back-transforms one vector at a time (zgemv) where the reference, given 400, does it blocked (zgemm), which moves VR by an ulp.
