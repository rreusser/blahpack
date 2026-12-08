# ztrmm: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — 2x2 complex register-tiled triangular multiply, in the reference's order

The reference (BLAS 3.12.1 `ztrmm.f`) walks B one complex element at a time
through eight branchy `side`/`uplo`/`transa` code paths. Our `base.js` computes
B in **2x2 complex tiles** (8 accumulator doubles — within V8's ~16-f64 spill
budget; a 4x4 complex tile is 32 doubles, over budget) plus the tile's 2x2
diagonal corner of B held in registers, keeping the reference's order of
operations for every element of B (ticket 0133):

- **All eight `side`/`transa` cases fold into one tile loop via effective
  strides.** `B := alpha*B*op(A)` is `B^T := alpha*op(A)^T*B^T`, a left-side
  problem with A's and B's strides swapped and `uplo` flipped; `transa` in
  `{transpose, conjugate-transpose}` swaps A's strides and flips `uplo` again
  (the `dtrmm` precedent). op = A^H is a hoisted sign `conjSign` applied to
  every imaginary A value at load, never a per-element branch.
- **The reference's order per element.** Each element's sum starts at its
  diagonal term (`op(A(i,i))*b_i`, a copy of `b_i` for a unit diagonal on the
  left, `alpha*b_i` on the right) and adds one complex product per term, in
  the reference's direction: away from the diagonal in an effective upper
  triangle and in the lower ones of (L,N,L) and (R,T/C,L), toward it in
  (L,T/C,U) and (R,N,U), where the tile's corner term comes last. `alpha` sits
  where the reference puts it: B is scaled once up front on the left with no
  transpose (`TEMP = ALPHA*B(K,J)`), the sum is scaled at the end on the left
  with a transpose (`B(I,J) = ALPHA*TEMP`), and on the right each factor is
  `alpha*op(A(k,j))` (`TEMP = ALPHA*A(K,J)`), packed per tile row into a fixed
  module-level buffer of 256 terms (`PACK`, not problem-sized; CONVENTIONS D4).
  A tile row longer than that runs 64 columns at a time with its partial sums
  in `PART` between strips, which changes no bits.
- **In-place ordering is preserved.** The effective-upper kernel walks 2-row
  tiles top-down and the effective-lower kernel bottom-up, so every row a tile
  reads is either not yet overwritten or cached from the tile's own 2x2
  diagonal corner of B. The odd remainder row is processed after the tiles
  (upper) or first (lower). The `alpha == 0` quick path (zeroing B) is
  preserved.
- **Verification tier**: bit-identical to the reference on every branch,
  signed zeros and Inf/NaN included (ticket 0133; the zero skips are in the
  FIDELITY section below; a NaN's sign and payload are the processor's). Pinned by the `refOrder_*`
  Fortran fixtures (all 24 `side`/`uplo`/`transa`/`diag` combinations, odd
  and even orders, tile rows past the 256-term strip and the 64-column block
  on the right; data mixing magnitudes 2^-12..2^12 with near-cancelling
  `+-(1 + k*2^-30)`), each run in column-major, row-major, reversed and
  general-stride storage of the same logical matrices with A's unread
  triangle NaN-poisoned (`test/test.strided.js`). `bench/ztrmm-opt/check.mjs`
  gates the shipped kernel against the preserved reference kernel bit for bit
  over the full interleaved B storage (catching stray writes), all
  combinations, complex alpha `{0, 1, general}`, col/row/general/negative
  strides, and asserts A is untouched.
- **Speedup**: ~2x against the reference loop order across modes and sizes
  (more for row-major B, where the reference's access pattern is
  cache-hostile); measured in `bench/ztrmm-opt/bench.mjs`. Restoring the
  reference's order cost nothing measurable at n = 512
  (`bench/audit-0133/ztrmm/conv/timing.out`).
- **Oracle preserved**: `bench/ztrmm-opt/variants/v0-reference.js`.

## [FIDELITY] base.js — the reference's zero and one skips (ticket 0156)

The reference skips an update whose multiplier is (0,0): `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the product by `A(K,K)` is inside the skip, so
such an element keeps its zero), `IF (A(K,J).NE.ZERO)` on the right; and on
the right with a transpose it scales column `K` of `B` by
`TEMP = ALPHA*op(A(K,K))` only when `TEMP.NE.ONE`.

- The scaling skip is taken in the tile itself: a diagonal factor of (1,0) on
  the right with a transpose copies B (per tile row, no cost).
- The zero skips: with finite data a skipped term would add a zero, which can
  change only the sign of a zero part. A cheap flag says whether a skip can
  happen at all (a (0,0) in B, found while scaling B on the left with no
  transpose, which leaves those entries as they are; a (0,0) in A's strict
  triangle on the right, from the triangle scan). When it is set, a result
  with a zero part is recomputed by `exactElem`, the element's reference loop
  with the skips, before the tile is stored (the rows it reads are still
  old). Finite nonzero data pays one flag test per tile.
- On the left with no transpose the scaled B must still show which entries
  were (0,0). `alpha*b` is (0,0) for a nonzero `b` only by underflow, and
  the reference does not skip such a term. The scaling loop already tests each
  product for (0,0) (to find the entries it leaves as they are); a product of
  (0,0) from a nonzero `b` stops it: that column is finished in the
  reference's order from there (`leftColumn`: rows above hold `TEMP`
  already), the columns after it run `referenceOrder` (still untouched), and
  the tiled path takes only the columns before it. No extra pass over B.
- A call runs a scalar reference-order path (`referenceOrder`, the preserved
  oracle with the reference's skips) when the skips can matter: a non-finite
  alpha; an Inf or NaN part in the part of A that is read; on the right, an
  Inf or NaN part in `B` together with a (0,0) in A's strict triangle or (with
  a transpose) a skipped scaling. A is scanned up front (sums of `0*x`
  along the contiguous direction, NaN exactly when an entry is Inf or NaN, in
  any order and without overflow; plus sums of `1/(|re|+|im|)` for (0,0) on
  the right; the non-unit diagonal is part of the triangle scan);
  `B` is scanned only when the right-side condition on A holds.
- Tests: `nonfinite_*`, `b_inf_*`, `alpha_inf_*`, `one_skip_*` and `a_inf_*`
  (one Inf at the far corner of A's strict triangle, the last entry a scan
  reads) fixtures (order 5, every `side x uplo x transa x diag` they apply
  to, four storage layouts with the unread storage poisoned by NaN and by a
  finite value, so a scan reading the wrong entries cannot hide a missed Inf
  behind a NaN), bit patterns from the reference,
  compared bit for bit, signed zeros included, in both modes in
  `test/test.strided.js` (ztrmm has no mixed real/complex arithmetic); the
  `b_inf` left cases take the tiled path. The `refOrder_*_zeros` fixtures
  (zero-heavy integer data: many exact zero results whose signs, -0
  included, come from the skips), `refOrder_LLNN_7x5_tiny` and the four
  `refOrder_L*N*_tinyhalf` (B, or the second half of its storage, scaled by
  2^-1073 so that some `alpha*B(K,J)` underflow to (0,0), the first one
  mid-column after scaled columns) pin the finite cases.
- Measured with the reference's order and these skips against the kernel
  before ticket 0133's reorder (finite random data, M = N = n, CPU time,
  interleaved processes, median of 5; `bench/audit-0133/ztrmm/conv/timing.out`):
  n = 8 +18-24% on the left with no transpose (the zero test in the scaling
  loop and the scan of A), +3-9% elsewhere; n = 64 -4% to +7%; n = 512 within
  +-2%. With (0,0) in A's strict triangle the right side also scans `B`:
  +2.7-2.9% at n = 128, about 2% at n = 256.
