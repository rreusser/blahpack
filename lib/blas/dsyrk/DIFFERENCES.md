# dsyrk: Differences from the Reference

Deviations of our translation (`lib/blas/dsyrk/`) from the BLAS 3.12.0
reference implementation (`dsyrk.f`).

---

## [OPTIMIZATION] base.js -- 4x4 register-tiled triangular kernel

The reference computes the stored triangle of `C` with rank-1 column updates
(no-transpose) or scalar dot products (transpose). Our `base.js` applies beta
to the stored triangle first (reference order), then accumulates
`alpha*op(A)*op(A)^T` with dgemm-style 4x4 register tiles: full tiles that lie
entirely within the triangle use the 16-accumulator K-loop; the
diagonal-straddling fringe and row/column remainders use scalar loops with
exact triangle bounds. Effective strides (`ar`, `ak`) derived from the
transpose flag cover both storage layouts. The opposite triangle of `C` is
never read or written.

- **Order of summation**: every element is formed in the reference's order.
  No-transpose (`axpy`): each tile's accumulators start from `C` (after the
  beta pass) and add `(alpha*A(j,l))*A(i,l)` for `l` ascending; the column
  factors `alpha*A(j..j+3,l)` (the reference's `TEMP`) are formed once per
  4-column block into a fixed 8 KiB module-level buffer, in strips of 256
  along `K` (a strip boundary stores and reloads the accumulators, which
  changes no bits). Transpose: each tile sums `A(l,i)*A(l,j)` from zero in `l`
  order and adds `alpha*TEMP` to the beta-scaled `C`; with `beta = 0` the
  beta pass stores `-0`, so `C = -0 + alpha*TEMP` is exactly the reference's
  `ALPHA*TEMP`, signed zeros included (ticket 0133, `bench/audit-0133/dsyrk.md`).
  Cost against the previous (dot-form) order, interleaved medians, `n = k`:
  no-transpose 1.21x at n = 8, 1.08-1.11x at n = 64, 0.90-0.96x at n = 512,
  0.48-0.73x at n = 2048; transpose unchanged (0.98-1.02x).
- **Verification tier**: bit-identical. 0 of 66744 calls (13392 cases x up
  to 5 layouts of `A` and `C` each, NaN-poisoned padding) differ from gfortran
  `DSYRK` (`-O2 -ffp-contract=off`) over every branch (uplo x trans x
  alpha {0, x} x beta {0, 1, x}), `N` in 0..33, 64, 129, `K` in
  0..33 (64 at the larger sizes), mixed-magnitude, near-cancelling and
  zero-laden data, also with Inf/NaN in `A` and with `-0` in `C`; and 0 of
  16200 calls with `K` in 255..700 (strip boundaries). Pinned in CI by the
  Fortran `refOrder_*` cases in `test/test.strided.js` (column-major,
  row-major and a mixed-sign general-stride layout) and gated bit for bit
  against the preserved reference kernel over the full `C` storage
  (`bench/dsyrk-opt/check.mjs`).
- **Measured**: 2.6-5.4x for col-major and row-major transpose modes,
  11-19x for row-major no-transpose (which has poor cache behavior in the
  reference kernel), at `n = k` in {128, 256, 512}; within ~10% of the
  shipped register-tiled dgemm roofline at `n = 512`
  (`bench/dsyrk-opt/bench.mjs`).
- **Oracle preserved**: `bench/dsyrk-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips (ticket 0156)

For `trans = 'no-transpose'` the reference updates column `j` of `C` only when
`A(j,l)` is nonzero (`IF (A(J,L).NE.ZERO)`).
With finite data the skip changes only the sign of a zero (`-0 + 0*a` is
`+0`). With an infinity or NaN in `A` it decides the result: the reference
leaves `C(i,j)` finite where an unskipped update would form `0*Inf = NaN`.

- The diagonal of `C` is accumulated first, in the reference's order. It is
  not finite exactly when row `j` of op(A) holds an infinity or NaN (or the
  sum overflows, or `C(j,j)` was not finite), so it detects the inputs for which
  the skips matter at no extra cost; the off-diagonal part of the triangle
  then runs a scalar reference-order path (`reference`) with the skips. A
  non-finite `alpha` runs that path for the whole triangle.
- With finite data the skips are kept wherever they can change a sign: the
  diagonal pass notes whether `A` holds a zero (a row with one is summed again
  with the skip); the scalar fringe and remainder cells skip only when `A`
  holds a zero; and a 4-column block whose strip of `K` holds a zero
  `A(j+c,l)` runs that strip in the reference's column order with the skip
  instead of the tile. Finite data without zeros takes the tiles alone.
- `trans = 'transpose'` has no skip in the reference (dot products).
- Tests: `skip_*` and `refOrder_*_zeros` fixtures (bit patterns from the
  reference) in `test/test.strided.js`, signed zeros included.
