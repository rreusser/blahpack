---
id: 0059
title: dlasq2's multi-block restore after its iteration limit differs from the reference
status: resolved
area: base
opened: 2026-11-22
resolved: 2026-12-09
---

## Problem

On the INFO = 2 exit (dqds iteration limit), DLASQ2 restores SIGMA and repacks the qd array, and repeats this for earlier blocks (label 145, `IF( I1.GT.1 ) … GO TO 145`). In the reference, the loop body uses I0..N0 and neither changes before `GO TO 145`, so a second pass re-processes the same block with the new SIGMA. If some `Z(4*I1-5) < 0` stops the I1 scan above 1, it loops forever. The JS sets `i0 = i1` before looping, so it processes a different block, still ending at `n0` rather than `n1`. The JS therefore deviates from the reference, and the reference itself looks wrong. Which behaviour to follow is a faithfulness-policy decision (docs/optimization-policy.md).

## Evidence

- `data/lapack-3.12.0/SRC/dlasq2.f` label 145 to `GO TO 145` (around lines 509–530): I0 and N0 are not updated; I1 and N1 are.
- `lib/lapack/base/dlasq2/lib/base.js`, label-145 loop: `i0 = i1;` before continuing.
- The single-block case (I1 = 1) is identical in both, and is now tested with `importWithConstants` (ticket 0051). The multi-block case needs a split matrix that reaches the limit, which the same hook makes possible.
- Found while writing the INFO = 2 test (2026-11-22).
- The value mutant `sigma = -z[ 4*n1-1 ]` -> `-z[ 4*n1 ]` (label-145 loop, `lib/lapack/dlasq2/lib/base.js`) survives because of this deviation (ticket 0058 sweep, 2026-12-09). The JS and the reference agree on a multi-block restore only when the next SIGMA is +-0 (an initial-split boundary): then both reprocessings are no-ops on the rows they differ in. The case `n7_iteration_limit_two_blocks` (test/fortran/test_dlasq2.f90, DLASQ2X with NBIG = 1*(N0-I0+1)) is one, and it kills the other mutants of that loop. There Z(4*N1) is also +-0, so the mutant adds a zero too; no input was found (several million searched, NBIG factors 0-8) where the two agree and the mutant differs. Settling this ticket, so the JS follows the reference on every multi-block exit, would let a reference case kill it.

## Reproduce

```bash
grep -n "i0 = i1" lib/lapack/base/dlasq2/lib/base.js
sed -n 509,530p data/lapack-3.12.0/SRC/dlasq2.f
```

## Resolution

2026-12-09. Decision: follow the reference exactly, except where it would loop forever. `lib/lapack/dlasq2/lib/base.js` no longer sets `i0 = i1`: every restore pass re-processes I0..N0 with SIGMA = -Z(4*N1-1), as the reference does. When the scan for the previous block leaves I1 where it started (I1 > 1, stopped by a negative Z(4*I1-5)), the JS stops and repacks instead of looping: the passes write only Z(4*K-5) and Z(4*K-3) for K > I0, never Z(4*I1-5) with I1 <= I0, so the reference repeats the same pass forever. The old JS looped forever there too (`i0 = i1` re-selected the same block). At this exit Z(4*I0-5) <= 0 always (it is a split marker), so the reference returns only when that marker is a zero (+-0) and no negative marker lies below it: then it makes exactly two passes, the second with SIGMA = -(+-0).

Tests: reference cases `n5_iteration_limit_restore_two_passes`, `n7_iteration_limit_restore_two_passes` (a split taken with SIGMA = 0 leaves Z(4*N1) nonzero, which kills the `-z[ 4*n1 ]` mutant) and `n6_iteration_limit_restore_zero_shift` (I0 = 2; the second pass with SIGMA = +0 still changes Z by rounding), all with DLASQ2X and NBIG factor 1; and a JS-only test where the reference would hang (dlasq3 stalled after a split with SIGMA > 0), whose expected output is computed from the reference's pass formula in the test. The divergence is documented in `lib/lapack/dlasq2/lib/index.js` (README "Known divergence").
