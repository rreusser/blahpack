---
id: 0120
title: dgehrd differs from the reference by about 1e-9 relative on a graded 8x8 matrix
status: resolved
area: accuracy
opened: 2026-11-27
resolved: 2026-11-28
---

## Problem

On a graded 8×8 matrix, the JS dgehrd differs from the reference DGEHRD by about 1e-9 relative, far above rounding. The difference carries through to dgeevx's eigenvalues, one eigenvector's sign, and a condition number.

## Evidence

- **Input:** A(i,j) = (LCG seed 1 in [-0.5, 0.5), filled column-major) × 4^(i-j), with N = 8, ILO = 1, IHI = 8.
- **Size of the difference:** the maximum relative difference from the reference (gfortran -O2 and -O0 agree with each other) is 1.24e-9. It occurs at H index 55: -0.7514763607842765 in the JS against -0.7514763617159963 in the reference.
- **Where it comes from:** the JS dhseqr, run on the reference's H, matches the reference bit for bit. So the difference is in dgehrd, dgehd2, dlarfg or dlarf; dnrm2 is a candidate.
- **Effect in dgeevx:**
  - BALANC = 'none' or 'permute': WR(1) = -1.08968004955314 against the reference's -1.0896800497009274;
  - BALANC = 'scale' or 'both': one eigenvector column has the opposite sign;
  - SENSE = 'right-vectors' with no vectors: RCONDV(1) = 0.2009 against 0.5816.
- These cases (n8, typ 2, unscaled) were left out of dgeevx's ticket-0110 battery.
- **Bisection (2026-11-28):** each step of DGEHD2 was replayed in the JS and in a scratch gfortran -O2 program, printing alpha, xnorm, beta, tau and all of A after each step. N = 8 takes the unblocked path, because NB = 32 ≥ NH.
  - **First differing operation:** DNRM2 of A(3:8,1) in step 1's DLARFG. The JS fast path (four accumulators, `lib/blas/base/dnrm2/lib/base.js`) gives 3480.3759853148176, and the reference's left-to-right Blue loop gives 3480.375985314817: one ulp, 1.3e-16 relative. dnrm2's `DIFFERENCES.md` documents this reordering as an optimization in the backward-error tier.
  - **No translation bug in dgehrd, dgehd2, dlarfg, dlarf or dlapy2:** with dnrm2 swapped for the preserved reference kernel (`bench/dnrm2-opt/variants/v0-reference.js`, through a Node resolve hook), every step and the final DGEHRD output (A and TAU) match the reference bit for bit.
  - **Amplification, step by step:** the largest |ΔA|/‖A‖_F after each step is 1, 1, 136, 8277, 11760 and 89061 eps. The relative difference in the norm of the column being reduced is 1e-16, 1e-16, 5e-14, 2e-11, 6e-11 and 6e-10. ‖A‖_F ≈ 3.5e3, while the subdiagonals produced from step 2 on are 0.48, 0.10, 0.096, 0.52, 0.047 and 0.75. ‖A‖_F is 5e3 to 7e4 times each of these. Each later column is what is left after cancellation among entries that much larger, so its direction, and the reflector built from it, carries an error relative to it that is that many times larger.
  - **The input, not the code, is ill-conditioned:** a one-ulp change to A(8,1) alone changes the JS H by up to 2.2e-9 relative, and changes H(8,7) from -0.7514763607842765 to -0.7514763624614389. Both the JS H and the reference H are backward stable: ‖QHQᵀ − A‖_F/‖A‖_F is 2.5e-16 with the fast path and 1.9e-16 with the reference order.
- **Remaining problem:** the reordered BLAS kernels prevent bit-exact comparison with the reference in general. That is ticket 0133. The n8 / typ 2 / unscaled dgeevx cases stay out of its battery until 0133 is settled: they still differ, as dgehrd does.
- **Found on the way:** ddot's and dasum's unrolled blocks summed each block before adding it to DTEMP; the reference adds term by term, from left to right. Both are fixed, each with a Fortran `reference_order` case that fails on the old code. The fix does not change this input's result.

## Reproduce

```bash
# Build the input above, then compare lib/lapack/base/dgehrd/lib/base.js
# with the reference DGEHRD built through test/run_fortran.sh (see test/fortran/test_dgehrd.f90).
ls test/fortran/test_dgehrd.f90 lib/lapack/base/dgehrd/lib/base.js
```

## Direction

Bisect the reduction step by step: compare dgehd2's reflectors (dlarfg) and their norms (dnrm2) with the reference's.

## Resolution

Explained, not a dgehrd defect: the first differing operation is a one-ulp difference in dnrm2's documented four-accumulator fast path, and with the reference-order dnrm2 dgehrd matches the reference bit for bit. The input is ill-conditioned for the reduction: a one-ulp change to A(8,1) moves H by 2.2e-9 relative, and both results are backward stable to 2.5e-16. The remaining problem, reordered BLAS kernels with no bit-exact oracle, is ticket 0133.
