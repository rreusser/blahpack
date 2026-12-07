---
id: 0017
title: Strides outside a routine’s contract are accepted silently and produce garbage
status: resolved
area: wrappers
opened: 2026-11-18
resolved: 2026-12-07
---

## Problem

Some strides are out of contract by inheritance from reference BLAS. `IDAMAX`/`IZAMAX` return no index for `INCX ≤ 0`, so any pivoting factorization given a negative first-dimension stride reads out of bounds and returns `info = 0`. The wrappers accept such strides without complaint, so the caller gets a wrong answer and no error.

## Evidence

- LEARNINGS.md #28: `dgetrf` with `strideA1 < 0` gives `IPIV = -1`, out-of-bounds swaps and `info = 0`. The same holds for the whole `getrf`/`gbtrf`/`sytrf`/`hetrf` family.
- LEARNINGS.md #1: a negative packed stride makes `zsptrf` corrupt the factor (`rcond = NaN`, `info = 0`).
- `dgetrf/lib/ndarray.js` validates `M` and `N` only.

## Reproduce

```bash
grep -n 'RangeError' lib/lapack/base/dgetrf/lib/ndarray.js
```

## Resolution

Fixed for the instances recorded here in 5ae972cb4b. The getrf family's garbage came from idamax/izamax returning -1 for a negative stride (the reference's INCX <= 0 return); they now walk any stride from offsetX like stdlib (lib/blas/{idamax,izamax}/DIFFERENCES.md). zsptrf's negative packed stride had the same cause. dgetrf, zgetrf, dgbtrf, dsptrf, zsptrf, dsytrf, zsytrf and zhetrf now give the same pivots and factors at row (or packed) stride -1 as at +1, bit for bit. dgetrf and zgetrf have regression tests comparing the two (N = 4 and 70) that fail on the old kernels; the idamax/izamax validation tests include negative strides in their layout invariance. LEARNINGS 2026-12-06 (tickets 0017, 0044, 0078).
