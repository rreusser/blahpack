
---

## [OPTIMIZATION] base.js -- Blocked substitution with 4x4 register tiles

The reference (BLAS 3.12.1 `dtrsm.f`) solves one unknown at a time with
scalar sweeps. Our `base.js` performs **block substitution**: for each 4-row
block it accumulates the update from already-solved blocks with a dgemm-style
4x4 register tile K-loop, then solves the 4x4 triangular diagonal corner with
scalar code in reference order -- dividing by the diagonal exactly as the
reference does (never reciprocal-multiplying, which would change the
rounding). This is the same recurrence with the updates re-associated, not a
different solve method. Effective strides fold the `(side, uplo, transa)`
cases together. `diag = 'unit'` never reads A's diagonal; A is never written.

- **Verification tier**: backward error (the tiled updates reorder summation;
  see `docs/optimization-policy.md`). Gated against the preserved reference
  kernel elementwise over the full `B` storage, plus a bit-identity check
  that `A` is never modified, over 11680 cases spanning all 16
  `side x uplo x transa x diag` combos, col/row/general strides for `A` and
  `B`, and sizes 0..33 with `M != N`, using well-conditioned triangular `A`
  (`bench/dtrsm-opt/check.mjs`).
  Documented for users in the README (module JSDoc Notes, 'Known divergence
  from the reference implementation'); ticket 0133's audit (bench/audit-0133/)
  found it could be made exact and chose to document it instead.
- **Measured**: 3.1-5.5x col-major and up to 9.9x row-major at
  `n` in {128, 256, 512} (`bench/dtrsm-opt/bench.mjs`). Sits below the dgemm
  roofline (5.2-5.4 vs 8.2 GF/s) because the sequential corner solves cannot
  be tiled; the tiled rectangle updates are what carry the win.
- **Oracle preserved**: `bench/dtrsm-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips, kept for non-finite input (ticket 0156)

The reference skips an update whose multiplier is zero: `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the division by `A(K,K)` is inside the skip, so
a zero `B(K,J)` is never divided), `IF (A(K,J).NE.ZERO)` on the right. The
tiled kernel multiplies anyway. With finite data that changes only the sign of
a zero (`x - 0*a` can turn a `-0` into `+0`), which the backward-error tier
does not promise. With an Inf or NaN it decides the result: the reference
leaves `B` finite where the tiled kernel forms `0*Inf = NaN` (or `0/0`).

- A call runs a scalar reference-order path (`referenceOrder`, the preserved
  oracle with the reference's skips) when the skips can matter: a non-finite
  `alpha`; a zero, Inf or NaN on a non-unit diagonal; an Inf or NaN in the
  strict triangle of A that is read; on the right, a zero in A's strict
  triangle together with an Inf or NaN in `B`. Otherwise the tiled path's
  result equals the reference's up to rounding and the sign of a zero.
- The diagonal is scanned up front (`MM` values: an Inf there need not show in
  the result, since `x/Inf = 0`). The strict triangle without a full scan: the
  first column block the tiled path solves reads all of it, and with the
  diagonal finite and nonzero an Inf or NaN there always reaches the block's
  result. The block's input is saved (`4*MM` values) and its result checked;
  only a non-finite result scans A, restores the block and, if A is the cause,
  switches to the reference order. A triangle of order below 16 is scanned up
  front instead; both ways send the same calls to the reference order. On the
  right, the strict triangle is scanned for zeros (a sum of `0/a`, NaN only for
  a zero or NaN), and only if it has one is `B` scanned (a sum of `0*x`).
  Both sums are order-independent, so the scan direction is a speed choice only.
- Not detected: an overflow to Inf inside a right-side solve with finite data
  and a zero in A (the reference would skip the `0*Inf`).
- Tests: `nonfinite_*`, `zero_diag_*`, `b_inf_*`, `alpha_inf_*` (order 5, every
  `side x uplo x transa x diag`, four storage layouts with the unread triangle
  NaN-poisoned) and `big_*` (order 17, past the small-size scan) fixtures,
  bit patterns from the reference, compared bit for bit in
  `test/test.strided.js`; the `b_inf` left cases take the tiled path and
  compare NaN/Inf positions exactly, finite values to rounding.
  `big_zero_*` (right side, one zero at an edge of the strict triangle next
  to an Inf in `B`) pin the zero scan's coverage in both orientations;
  `big_diag_inf_*` (order 17, an Inf and a -Inf on the diagonal) the diagonal
  scan. A further test wraps A and B in access-logging proxies and checks that
  the scans and the saved block read only the referenced triangle of A (no
  diagonal when unit) and the `M`-by-`N` entries of B, never write A, over
  every `side x uplo x transa x diag`, orders 5 and 17, three layouts.
- Measured (finite random data, M = N = n, one process per variant, warmed
  up, median of 7): n = 8 +22-30%, n = 16 +13-22% (the up-front scan and the
  extra branches on a call of a few microseconds); n = 128 +0.3-0.5% left,
  +1.5% right; n = 256 0-1%. The up-front diagonal scan of orders 16 and up
  adds about 1% (some 15 ns) at n = 16 and nothing measurable at n = 128. With zeros in A's strict triangle the right side
  also scans `B`: +3-3.8% at n = 128, +1.8% at n = 256.
