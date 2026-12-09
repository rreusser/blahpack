---
id: 0039
title: The gesvx and gbsvx drivers return early on `nrhs === 0` where the reference does not
status: resolved
area: base
opened: 2026-11-20
resolved: 2026-12-09
---

## Problem

The reference `xGESVX`/`xGBSVX` still factor, estimate `RCOND` and compute `RPVGRW` when `NRHS = 0`. The JS `base.js` returns as soon as `N === 0 || nrhs === 0`, so `AF`, `rcond` and `RPVGRW` are left unset for `nrhs = 0`. That is a divergence from the Fortran baseline (CONVENTIONS V10 says quick returns mirror the Fortran). Recorded only in prose in PR #27.

## Evidence

- `lib/lapack/base/dgesvx/lib/base.js:126`: `if ( N === 0 || nrhs === 0 ) {`
- The same guard in `dgbsvx`, `zgesvx`, `zgbsvx` (PR #27, "Follow-ups").

## Reproduce

```bash
grep -n 'nrhs === 0' lib/lapack/base/{d,z}g{e,b}svx/lib/base.js
```

## Resolution

Branch svx-checks-0165. The N = 0 / NRHS = 0 quick returns are gone from dgesvx, zgesvx, zgbsvx, dposvx, zposvx (N = 0 || nrhs = 0) and dppsvx, zppsvx (N = 0), as the reference has none: with NRHS = 0 they equilibrate, factor and compute RCOND and the pivot growth; with N = 0 they set FERR = BERR = 0 and RPVGRW = 1. Reference fixtures nrhs_zero, nrhs_zero_equil (or _fact_e/_E) and n_zero_nrhs2 in all 10 drivers check it bit for bit.
