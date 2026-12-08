
---

## [OPTIMIZATION] base.js -- 4x4 register-tiled in-place triangular multiply

The reference (BLAS 3.12.1 `dtrmm.f`) updates `B` with scalar rank-1 sweeps.
Our `base.js` caches the 4x4 diagonal corner of `B` in registers before
overwriting it, then splits each block's K-loop into that scalar triangular
corner (honoring `diag`) plus a dense dgemm-style 4x4 register tile for the
uniform part. Effective strides fold the `(side, uplo, transa)` cases
together, so one kernel covers all 16 combinations in both storage layouts.
Tiles are processed in an order that preserves the reference's in-place
dataflow: every `B` value is read before it is overwritten. `diag = 'unit'`
never reads A's diagonal; A is never written.

Each entry is summed in the reference's order (ticket 0133): the diagonal
term first, then one term at a time moving away from the diagonal, which
puts the corner before the uniform part where the effective triangle is
upper or the reference sums downward ((left, no-transpose, lower) and
(right, transpose, lower) walk the uniform part with negative steps), and
after it otherwise. `alpha` goes where the reference puts it: on `B` for
the left side without a transpose (each entry of `B` is multiplied by alpha
where it is read, or, from order 128 (`PRE`), `B` is scaled in place first;
both give the bits of the reference's `TEMP = ALPHA*B(K,J)`), on the finished sum for
the left side with a transpose, and on each entry of A for the right side
(`TEMP = ALPHA*A(K,J)`). On the right the products `alpha*A` for one 4-row
tile are formed once in a fixed module-level strip of 4096 entries (`PS`,
128 KiB, not problem-sized) and reused across the tile's columns; a tile
whose uniform part is longer multiplies by `alpha` in the loop.

- **Verification tier**: bit-identical. 0 of 11840 column-major cases differ
  from gfortran `DTRMM` (`-O2 -ffp-contract=off -march=armv8-a`) over all 16
  `side x uplo x transa x diag` branches, `alpha` in {0, 1, -1, 0.5,
  0.7364...}, `(M, N)` in 0..33 square and `M != N`, 64, 129, and 0 of 59200
  against the preserved reference kernel in five layouts (column-major,
  padded with an offset, row-major, negative strides, non-unit strides), on
  mixed-magnitude data (`bench/audit-0133/common/check.mjs dtrmm`); also 0
  differences, signed zeros and NaN bits included, with 15% signed zeros and
  15% small integers in A and B (`ZEROS=1`), with 2% Inf/-Inf/NaN on top,
  and with 10% entries of +-2^-1074 (`bench/audit-0133/dtrmm/conv/nf/`). The
  path past the strip agrees with the reference kernel when the strip is
  cut to 8 entries (every branch, orders up to 40).
  Pinned in CI by the Fortran `refOrder_*` cases in `test/test.strided.js`:
  every branch with mixed-magnitude, near-cancelling, signed-zero and
  underflowing (+-2^-1074) data in five layouts; `refOrder_*17` and
  `refOrder_pre_*` (orders 17 and 130 on the left without a transpose);
  `refOrder_big_*` (order 4105, past the strip). Gated bit for bit against
  the preserved reference kernel (`bench/dtrmm-opt/check.mjs`).
- **Measured**: 4.7-6.3x col-major and up to 13.5x row-major at
  `n` in {128, 256, 512}; reaches the shipped register-tiled dgemm roofline
  (8.1 vs 8.0 GF/s at n=512) (`bench/dtrmm-opt/bench.mjs`). The reference
  order, with the signed-zero handling below, against the previous order
  (one process, the two kernels alternated, minimum of 15-60 batches; mean
  over the eight `side x uplo x transa` combos, alpha = 0.7): n = 8 +13-14%
  (single combos -4% to +9%), n = 64 +4-5%, n = 128 +3%, n = 512 0.98-0.99
  both layouts (alpha = 1: 1.01). At n = 2048 the strip makes the right side
  faster (0.69-0.74 for (right, lower, transpose); 0.97 (right, upper,
  no-transpose); (left, upper, no-transpose) 0.88).
- **Oracle preserved**: `bench/dtrmm-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips (ticket 0156)

The reference skips an update whose multiplier is zero: `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the product by `A(K,K)` is inside the skip,
so a zero `B(K,J)` keeps its own sign), `IF (A(K,J).NE.ZERO)` on the right.
The tiled kernel adds every term. A skipped term is a signed zero, so with
finite data the two differ only when the result is zero, and then only in
its sign; with an Inf or NaN the skip decides the result (the reference
leaves `B` finite where the tiled kernel forms `0*Inf = NaN`). Both are
matched:

- A call runs a scalar reference-order path (`referenceOrder`, the preserved
  oracle with the reference's skips) when the skips can matter beyond the
  sign of a zero: a non-finite `alpha`; an Inf or NaN in the part of A that
  is read; on the right, a zero in A's strict triangle together with an Inf
  or NaN in `B`. (The tiled kernel reads `B` before overwriting it in an
  order that does not let a first block see all of A, so A is scanned up
  front: sums along the contiguous direction, plus reciprocal sums for zeros
  on the right, and `B` is scanned only when A has a zero.)
- Otherwise every result the tiled kernel computes as an exact zero is
  recomputed with the skips (`refEntry`, same order) before it is stored;
  the rows it reads are still unchanged at that point. On the right this
  runs only when the scan found a zero in A's strict triangle; on the left
  without a transpose a zero test per result (16 compares per 4x4 tile). On
  the left with a transpose the reference has no skips.
- When `B` is scaled in place (left, no transpose, order >= 128),
  `alpha*B(K,J)` can underflow to a zero where `B(K,J)` is not, a term the
  reference does not skip. The scaling loop stops at the first such entry;
  that column is finished with the reference's loops (`mixedColumn`, which
  knows which of its entries are already scaled) and every later column
  with `referenceOrder` (the columns of `B` are independent).
- Tests: `nonfinite_*`, `b_inf_*`, `alpha_inf_*` fixtures (order 5, every
  `side x uplo x transa x diag`, four storage layouts with the unread triangle
  NaN-poisoned) and the `finite_b_right_*` fixtures (M = 3, finite B, zeros
  in A; four B layouts with NaN or finite padding), bit patterns from the
  reference, compared bit for bit in `test/test.strided.js`; the signed-zero
  and underflow classes of the `refOrder_*` cases above.
- Measured: the A scan costs about 1-3% at n = 128-512 and more at small
  sizes (n = 8 +35%, n = 16 +16% when it was added). The zero recompute
  costs one compare per result on the left without a transpose and nothing on
  the right unless A's strict triangle holds a zero; it is part of the
  figures above.
