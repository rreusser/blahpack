---
id: 0156
title: Triangular solves and multiplies drop the reference's skip of a zero B(K,J): an Inf in A gives NaN
status: open
area: base
opened: 2026-12-07
---

## Problem

Reference ZTRSM, DTRSM, ZTRMM and DTRMM (and the level-2 TRSV/TBSV/TPSV family) skip a column update when the solved or multiplied entry is zero: `IF( B( K, J ).NE.ZERO ) THEN ... B( I, J ) = B( I, J ) - B( K, J )*A( I, K )`. The JS kernels (register-tiled, ticket 0133) update unconditionally. With an Inf or NaN in A above a zero component, `0*Inf` puts NaN in B where the reference leaves it finite; with finite A, `x - 0*a` can turn a -0 into +0, so signed zeros differ (e.g. zgetrs on A = -I with b = (0, -0): gfortran gives (0, -0), the JS (-0, -0)). The skip is part of the reference's result, not only an optimization, and no test or DIFFERENCES.md records the deviation.

## Evidence

- Found by the ticket 0152 sweep (equilibration drivers, 2026-12-07): `ztrsm( 'left', 'upper', 'no-transpose', 'non-unit', 2, 1, (1,0), A = [[1, Inf],[0, 1]], B = [1, 0] )` returns B = [NaN, NaN, 0, 0]; the reference skips the zero and returns [1, 0, 0, 0].
- `.NE.ZERO` tests: ztrsm.f 6, dtrsm.f 7, ztrmm.f 6; the JS has 1 (ztrsm), 1 (dtrsm), 2 (ztrmm) zero checks, none of them these skips. lib/blas/ztrsm/DIFFERENCES.md does not mention it.
- The zposvx signed-zero case of the sweep had to avoid an all-zero B entry because of this.
- 2026-12-07 (scope): every reference BLAS routine with a data-dependent zero skip: the level-2 triangular routines (d/z tr, tb, tp × mv, sv; `IF (X(J).NE.ZERO)`), the rank updates (dger, zgeru, zgerc, d/z syr, her, syr2, her2, spr, hpr, spr2, hpr2), the level-3 dtrsm, ztrsm, dtrmm, ztrmm (`IF (B(K,J).NE.ZERO)`), and dsyrk, zsyrk, dsyr2k, zsyr2k, zher2k (`IF (A(J,L).NE.ZERO)`): 32 routines. zherk has no such skip. Fix plan: the test inline in per-column loops; for register-tiled kernels, a scan of the operand read for a non-finite value, falling back to a reference-order scalar path with the skips (the skip changes a result only through 0*Inf, and signed zeros, which the backward-error tier does not promise).

## Reproduce

```bash
grep -n "NE.ZERO" data/lapack-3.12.1/BLAS/SRC/{z,d}tr{s,m}m.f data/lapack-3.12.1/BLAS/SRC/{z,d}t{r,b,p}sv.f
```

## Resolution

Fixed in 626ff46fea and d817d7fec7. All 32 reference BLAS routines with a data-dependent zero skip now honor it: 21 already did (now pinned by tests); dtrmv and dtrsv skip per block, and dsyrk and dsyr2k detect a non-finite row through the diagonal, both at no measurable cost; dtrsm, ztrsm, dtrmm and ztrmm scan their inputs for a non-finite value up front and fall back to a reference-order path, which costs about 25-40% at order 8 and about 1% from order 128. Every case is checked bit for bit against Fortran fixtures; layout-invariance and access-logging tests catch a scan that misroutes a call. A documented divergence was tried (59f19944e5) and reverted in favor of exactness.

## Reopened 2026-12-07

zherk was wrongly listed as having no zero skip: zherk.f lines 302 and 326 skip a zero A(J,L) (IF (A(J,L).NE.DCMPLX(ZERO))) in the no-transpose branches. lib/blas/zherk has no skip, so A = [0; Inf], N = 2, K = 1, uplo = 'lower', alpha = beta = 1, C = [(1,0),(2,3);*,(4,0)] gives C(1,0) = (NaN, NaN) where the reference leaves (2, 3). Found by the ticket 0133 audit (2026-12-07); its reference-order zherk prototype has the skip.
