---
id: 0156
title: Triangular solves and multiplies drop the reference's skip of a zero B(K,J): an Inf in A gives NaN
status: resolved
area: base
opened: 2026-12-07
resolved: 2026-12-07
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

Fixed in 626ff46fea for dtrmv, dtrsv, dsyrk and dsyr2k (zero skips restored at no measurable cost); the other 21 routines with a skip already had it, and regression tests in all 25 now fail if it is dropped. dtrsm, ztrsm, dtrmm and ztrmm keep their blocked kernels: honoring the skips (a scan for non-finite input plus a reference-order fallback, in 626ff46fea) cost 7-35% at order 8 and 1.5-3% at order 128, so it was reverted in the next commit. Instead each README's 'Known divergence from the reference implementation' (module JSDoc ## Notes) and DIFFERENCES.md [SEMANTICS] say that an Inf or NaN can give NaN where the reference is finite, and the 'zero skips' tests allow exactly that: NaN where the reference is finite, every other entry to rounding.
