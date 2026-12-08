
---

## [OPTIMIZATION] base.js -- blocked substitution in the reference's order

The reference (BLAS 3.12.1 `dtrsm.f`) solves one unknown at a time with
scalar sweeps. Our `base.js` folds the eight `(side, uplo, transa)` cases
into one upper-triangular backward substitution via effective strides
(`side = 'right'` transposes the problem, `transa` swaps A's strides, a lower
triangle is index-reversed) and solves it in 4-row blocks from the bottom up,
four columns of B at a time, with a 4x4 register tile. Each entry starts from
`alpha*b` and subtracts one term at a time from the far end toward the
diagonal, the reference's per-element order; the 4x4 corner subtracts the far
column first, then divides by the diagonal (left) or multiplies by its
reciprocal `1/A(j,j)` (right), as the reference does. With `side = 'right'`
and a transpose the solve uses the unscaled B and B is multiplied by alpha
once every column is solved, in storage order (the reference's
`IF (ALPHA.NE.ONE) B(I,K) = ALPHA*B(I,K)` after column K gives the same
products; scaling each 4-row block as it is finished cost 5-8% at n = 512
column-major, where a row of B spans pages 4 KB apart).
`diag = 'unit'` never reads A's diagonal; A is never written.

- **Verification tier: bit-identical** (ticket 0133) on 12 of the 16
  `side x uplo x transa x diag` branches, signed zeros included: 0 of 8880
  column-major cases on those branches differ from gfortran
  (`-O2 -ffp-contract=off -march=armv8-a`), with mixed-magnitude random data,
  with exact `+-0` entries (`ZEROS=1`) and with zero-heavy small-integer data
  (`ZH=1`), and every layout (row-major, negative and general strides,
  padding) gives the column-major bits (`bench/audit-0133/dtrsm/conv-check.mjs`).
  Pinned by the `refOrder_*` fixtures in `test/test.strided.js` (every
  branch; triangle orders reaching every remainder-row count and the saved
  first block, every remainder-column count; four layouts) and by
  `bench/dtrsm-opt/check.mjs`, which compares the shipped kernel with
  `v0-reference.js` bit for bit on those branches.
- **Remaining divergence: backward-error tier on (left, lower, transpose) and
  (right, lower, no-transpose)**, both diagonals. These fold to the branches
  whose reference order sums outward from the diagonal: row `i` starts with
  the term of row `i+1`, so a row cannot start before the next one is solved,
  and the reference order admits only a one-row kernel (one load of B per
  multiply-add, against half a load in the 4x4 tile). The kernel keeps its
  tile there: each update summed from zero, nearest the diagonal first, then
  subtracted from `alpha*b`, then the corner terms nearest first. The
  reference order with a one-row kernel measured 1.44-1.56x the tile's time
  at n = 128 and 512 (1x16 kernel; 1x4 1.9-2.0x, 1x8 1.45-1.55x;
  `bench/audit-0133/dtrsm.md`, prototypes `proto.js`, `proto-1x4.js`,
  `proto-1x8.js`). On the right the diagonal is applied by the reciprocal,
  as in the reference, and the remainder rows and columns are solved in the
  reference's order, so a triangle of order below 4 or fewer than 4 columns
  are bit-identical there too. Gated against `v0-reference.js` at a relative
  tolerance `1e-12 * max(4, M, N)` in `bench/dtrsm-opt/check.mjs`; the
  `refOrder_*` fixtures of these branches are compared to `1e-13` of the
  largest entry, and with no zero in the input to the tile's order bit for bit
  (`roTileOrder`), with every layout giving the column-major bits.
- **Zero results**: the reference skips a zero multiplier
  (`IF (B(K,J).NE.ZERO)` on the left with no transpose, with the division
  inside the skip; `IF (A(K,J).NE.ZERO)` on the right). With finite data a
  skipped term adds a zero, which can change only the sign of a zero result;
  on the two outward branches the tile's order can too. A tile (or remainder
  row) whose result holds a zero is solved again in the reference's order
  with its skips (`refRows`), from its input, which the tile has not yet
  overwritten: on the left with no transpose, on the outward branches, and on
  the right when A's strict triangle may hold a zero. The signs of zero
  results are the reference's on all 16 branches (the `*_zeros*` fixtures;
  `ZH=1` above: 0 of 11840 cases differ in the sign of a zero, against 6924
  before). A solved entry that is nonzero before its division by the diagonal
  and underflows to zero after it is not skipped by the reference (its test
  comes before the division) but would be by `refRows`; against gfortran
  this changed the sign of a later zero on the left with no transpose, the
  only branch whose skip precedes a division (left transpose has no skip; the
  right side tests A, not the solved value). `refRows` reports the row where
  it happens, and `finishLeft` finishes that column block in the reference's
  column sweep. Pinned by the `*_tiny*` fixtures (B entries near 2^-1074,
  diagonals 1024 and 2048, alpha 1 and 0.5, all 16 branches); the version
  without this fallback failed 4 of them, all left no-transpose.
- **Timing against the previous (reordered) kernel** (interleaved processes,
  median of 5 to 9, M = N = n, non-unit, alpha = 0.7, on a machine shared with
  other benchmarks, run-to-run spread about +-3%; `bench/audit-0133/dtrsm/`
  `timing.sh`, `timing-nrhs.sh`, results in `timing*.txt`): at n = 64 every
  branch measured 0.95-1.02; at n = 512 the left side and right no-transpose
  upper 0.95-1.01 (one run of left upper no-transpose row-major 1.03-1.04),
  right lower transpose 1.01-1.02, right upper transpose column-major
  1.03-1.04 (0.99 at n = 1024; with alpha = 1, which skips the alpha pass,
  0.94), and the outward right lower no-transpose column-major 1.04 (1.01 at
  n = 1024; the zero check alone measured within noise). At n = 8 the left
  side and right no-transpose 0.86-1.00, right transpose 1.14-1.16 (the alpha
  pass). One right-hand side (n = 512 and 64): 0.97-1.02.
- **Oracle preserved**: `bench/dtrsm-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips, kept for non-finite input (ticket 0156)

The reference skips an update whose multiplier is zero: `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the division by `A(K,K)` is inside the skip, so
a zero `B(K,J)` is never divided), `IF (A(K,J).NE.ZERO)` on the right. The
tiled kernel multiplies anyway. With finite data that changes only the sign of
a zero (`x - 0*a` can turn a `-0` into `+0`), which the zero-result check
above restores. With an Inf or NaN it decides the result: the reference
leaves `B` finite where the tiled kernel forms `0*Inf = NaN` (or `0/0`).

- A call runs a scalar reference-order path (`referenceOrder`, the preserved
  oracle with the reference's skips) when the skips can matter: a non-finite
  `alpha`; a zero, Inf or NaN on a non-unit diagonal; an Inf or NaN in the
  strict triangle of A that is read; on the right, a zero in A's strict
  triangle together with an Inf or NaN in `B`. Otherwise the tiled path's
  result equals the reference's (up to rounding on the two outward branches).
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
  match bit for bit too, but on (left, lower, transpose), which compares
  NaN/Inf positions exactly and finite values to rounding.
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
