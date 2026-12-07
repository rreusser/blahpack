---
id: 0038
title: `dlaswp` and `zlaswp` order their parameters differently
status: resolved
area: wrappers
opened: 2026-11-20
resolved: 2026-12-07
---

## Problem

The real and complex row-interchange routines have the same Fortran signature, but the JS puts the row-increment argument in different places: `dlaswp` takes `inck` before `IPIV`, `zlaswp` takes `incx` last and names it differently. A caller who switches dtype gets silently shifted arguments. Recorded only in prose in PR #27. Related: ticket 0007 (sibling contracts are not compared).

## Evidence

- `lib/lapack/base/dlaswp/lib/dlaswp.js:46`: `dlaswp( order, N, A, LDA, k1, k2, inck, IPIV, strideIPIV )`
- `lib/lapack/base/zlaswp/lib/zlaswp.js:39`: `zlaswp( order, N, A, LDA, k1, k2, IPIV, strideIPIV, incx )`
- The `ndarray.js` forms differ the same way.

## Reproduce

```bash
grep -n '^function' lib/lapack/base/{d,z}laswp/lib/{d,z}laswp.js lib/lapack/base/{d,z}laswp/lib/ndarray.js 2>/dev/null
```

## Resolution

Fixed in 6a189f474a: zlaswp now takes dlaswp's arguments, ( N, A, strideA1, strideA2, offsetA, k1, k2, inck, IPIV, strideIPIV, offsetIPIV ) with k1 <= k2. inck < 0 applies the pivots from k2 down to k1, inck = 0 applies them in order, and the layout wrapper is ( order, N, A, LDA, k1, k2, inck, IPIV, strideIPIV ) for both. The six LAPACK callers (zgetrf, zgetrf2, zgbtrf, zgetrs, zgesc2, zlatdf) are updated. A test checks d/z parity across both orders, inck in {-1, 0, 1} and strideIPIV of +2 and -2. New gfortran cases (zgetrs last_pivot_swap, zlatdf lookahead_row_interchange) and a pivoting 80x70 zgetrf test cover the pivot ranges the callers pass. The breaking change is in CHANGELOG.md.
