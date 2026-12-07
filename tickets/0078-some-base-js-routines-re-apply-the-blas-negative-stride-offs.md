---
id: 0078
title: Some base.js routines re-apply the BLAS negative-stride offset and read out of bounds
status: resolved
area: strides
opened: 2026-11-23
resolved: 2026-12-07
---

## Problem

In the stdlib ndarray convention, `offsetX` already addresses the first logical element, whatever the stride's sign. A `base.js` that also applies the BLAS start-index rule for a negative stride (`ix = offsetX - (N-1)*strideX`) starts past the end of the vector. Out-of-range typed-array reads return `undefined`, so the result is NaN. Every caller that passes a negative stride inherits the wrong result. Nothing compares a routine's negative-stride results with its positive-stride results on the same logical vector:
- the wrapper replay compares the wrapper with `ndarray.js`, which share `base.js`;
- the property harness's negative-stride layouts cover only routines with harness validation.

## Evidence

- `lib/lapack/base/dlassq/lib/base.js:68` (and `zlassq/lib/base.js:79`): `if ( strideX < 0 ) { ix = offsetX - (( N - 1 ) * strideX); }`.
- `dlassq` on [3,4] with stride 1 gives scale 1, sumsq 25. The same logical vector stored as [4,3] with stride -1 and offset 1 gives sumsq NaN.
- This propagates to every Frobenius norm built on *lassq: `dlangt('frobenius', 2, …, [3,4], -1, …)` returns NaN; expected sqrt(27). Reported by a wave-2 agent for ticket 0069.
- Related: ticket 0044 (negative strides in the scaled triangular solvers).
- 2026-12-04 (ticket 0137): `dlarf` and `zlarf` started their trailing-zero scan of `v` at `offsetV` (logical element 1) when `strideV < 0`, the BLAS rule, and stepped off the vector; a zero `v(1)` dropped the last element of the reflector. Fixed, with tests that compare `strideV = -1` against `+1`; the `dlarf` layout wrapper also took the length of `v` from M for `side = 'right'`. The new `dlarf1f`/`dlarf1l`/`zlarf1f`/`zlarf1l` test every fixture case at `strideV = -1, -2`.

## Reproduce

```bash
grep -rn "if ( strideX < 0 )" lib/lapack/base/dlassq/lib/base.js lib/lapack/base/zlassq/lib/base.js
```

## Direction

Add a replay variant at the `ndarray.js` level. For each recorded call and each float vector with a positive stride, rebuild the vector reversed with a negative stride (offset at its first logical element, unused slots NaN), and require the results to match the positive-stride call. That needs the vector's true length, which the length audit already measures.

## Resolution

Fixed in 5ae972cb4b: dlassq and zlassq no longer apply the BLAS start-index rule on top of offsetX (dlarf/zlarf were fixed under ticket 0137). dlassq on [4, 3] at stride -1, offset 1 gives sumsq 25, and dlangt's four norms match between stride -1 and +1 (regression test, fails on the old code); the dlassq/zlassq negative-stride tests now pass the offset of the first logical element. grep for a stride-sign branch in lib/*/*/lib/base.js is now empty. LEARNINGS 2026-12-06.
