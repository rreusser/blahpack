---
id: 0158
title: zgemm has no K = 0 quick return, so with beta = 1 an (Inf, 2) in C becomes (Inf, NaN) and -0 becomes +0
status: resolved
area: base
opened: 2026-12-08
resolved: 2026-12-08
---

## Problem

Reference ZGEMM returns at once when `(ALPHA = 0 or K = 0) and BETA = (1,0)` (zgemm.f line 276), leaving C untouched. `lib/blas/zgemm/lib/base.js` returns early only for `M = 0` or `N = 0` (and alpha = 0 with beta = 1), so with K = 0 and beta = (1,0) it recomputes C as alpha*0 + 1*C: a C entry (Inf, 2) becomes (Inf, NaN) (`1*cI + 0*cR`) and -0 becomes +0. A caller passing K = 0 sees NaN appear in C.

## Evidence

- `lib/blas/zgemm/lib/base.js` lines 64-75 (quick returns), against zgemm.f 275-276.
- Ticket 0133 audit (2026-12-07, `bench/audit-0133/zgemm.md`): reproduced on the shipped base.js. `bench/zgemm-opt/variants/v0-reference.js` lacks the same quick return; `bench/audit-0133/zgemm/ref-fixed.js` has it and matches gfortran bit for bit.
- dgemm has the reference quick return.
- 2026-12-08: the same class, the other way: dgemm (transa not N), dsyrk and dsyr2k (trans T), zherk and zher2k (trans C) returned `beta*C` for every K = 0, where the reference skips work only for alpha = 0 and its dot-form branches still store `alpha*0 + beta*C` (NaN for an infinite alpha; a zero's sign can change). zsyrk and zsyr2k were already right.

## Reproduce

```bash
node --input-type=module -e "import zgemm from './lib/blas/zgemm/lib/base.js'; import C128 from '@stdlib/array/complex128/lib/index.js'; import Z from '@stdlib/complex/float64/ctor/lib/index.js'; const C = new C128( [ Infinity, 2, -0, -0 ] ); zgemm( 'no-transpose', 'no-transpose', 2, 1, 0, new Z( 1, 0 ), new C128( 1 ), 1, 2, 0, new C128( 1 ), 1, 1, 0, new Z( 1, 0 ), C, 1, 2, 0 ); console.log( new Float64Array( C.buffer ) ); // reference: Inf, 2, -0, -0"
```

## Resolution

Fixed in f67457bcd3: zgemm has the full quick return; dgemm, dsyrk, dsyr2k, zherk and zher2k form alpha*0 + beta*C for K = 0 in their dot-form branches. Fortran fixtures with Inf, NaN and -0 in C and non-finite alpha (k_zero_*) pin every branch in both modes.
