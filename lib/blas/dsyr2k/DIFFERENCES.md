# dsyr2k: Differences from the Reference

Deviations of our translation (`lib/blas/dsyr2k/`) from the BLAS 3.12.0
reference implementation (`dsyr2k.f`).

---

## [OPTIMIZATION] base.js -- 4x4 register-tiled triangular kernel

The reference computes the stored triangle of `C` with rank-2 column updates
(no-transpose) or paired scalar dot products (transpose). Our `base.js` applies
beta to the stored triangle first (reference order), then accumulates the two
rank-k products in **two sequential tiled passes** over the triangle:
`C += alpha*op(A)*op(B)^T`, then `C += alpha*op(B)*op(A)^T`. The second pass is
the first with `A` and `B` swapped, so a single private helper (`tiled`)
parameterized by the two matrices' effective strides serves both. Each pass
uses dgemm-style 4x4 register tiles: full tiles that lie entirely within the
triangle use the 16-accumulator K-loop; the diagonal-straddling fringe and
row/column remainders use reference-style scalar loops with exact triangle
bounds. Effective strides (`ar`, `ak`) and (`br`, `bk`) derived from the
transpose flag cover both trans modes and both storage layouts with a single
kernel. The reference's `if (a !== 0.0 || b !== 0.0)` skip-guards are dropped
inside the tiled loops (dgemm/dsyrk precedent); see the next section for
where they are kept. The opposite triangle of `C` is
never read or written, and `A` and `B` are never written.

The two products are deliberately **not** fused into a single tile pass: that
would require 32 accumulators, which spills past V8's ~16 f64 registers (proven
in `bench/dgemm-opt/`).

- **Order of summation, transpose**: the reference's. Each tile sums
  `A(l,i)*B(l,j)` (pass 1) or `B(l,i)*A(l,j)` (pass 2) from zero in `l`
  order and adds `alpha*TEMP` to `C`, which is the reference's
  `(BETA*C(I,J) + ALPHA*TEMP1) + ALPHA*TEMP2`; with `beta = 0` the beta pass
  stores `-0`, so pass 1 gives exactly the reference's `ALPHA*TEMP1`, signed
  zeros included (before, it stored `+0` and `0 + ALPHA*TEMP1` turned a `-0`
  into `+0`). With `K = 0` the reference still forms `ALPHA*0` terms, and so
  does the kernel.
- **Order of summation, no-transpose**: departs (a considered divergence,
  CONVENTIONS X8, ticket 0133). The reference adds `A(i,l)*TEMP1` and then
  `B(i,l)*TEMP2` into `C(i,j)` for each `l` in turn; the kernel adds two dot
  products, each summed from zero and scaled by `alpha` once, one after the
  other. Only the rounding of a nonzero result differs: when an element's
  result is zero (either sign), the kernel forms that element again in the
  reference's order, with the reference's skips, from its value after the beta
  pass (`refCell`; a tile's 16 values are kept in a fixed 16-element scratch
  `SAVE`, and a tile is checked for a zero before any is formed again), so a
  zero result matches the reference exactly, sign included (CONVENTIONS
  X8(c)). Before, a `-0` could come out as `+0` or the reverse (145 of the
  audit's elements; 3,169 with `-0` in `C`; 1,570 with Inf/NaN). Cost,
  against the kernel without it (interleaved medians, `n = k`, no-transpose,
  `bench/audit-0133/dsyr2k/conv/timing-shipped-n.txt`): random data
  0.95-0.98x at n = 8, 1.02-1.03x at n = 64, 0.97-1.02x at n = 512;
  zero-heavy data (`A`, `B` in {+-0, +-1}, `C = -0`, more than half the
  results zero, `zbench.mjs`) 1.6-1.8x at n = 8 and 64 and 0.85-1.25x
  (noisy) at n = 512. Matching the order fully costs more than a little at large
  sizes: a fused 4x4 tile in
  the reference's order (`bench/audit-0133/dsyr2k/conv/exact-base.js`,
  bit-identical to gfortran on every case of the audit's matrix), after one
  tuning round (4-wide diagonal chains, fused diagonal blocks, 2x4 tiles,
  pointer increments, strip lengths 64..1024), measured against this kernel
  (interleaved medians, `n = k`, `bench/audit-0133/dsyr2k/conv/timing-exact.txt`):
  0.84-0.89x at n = 8, 1.04-1.06x at n = 64, 1.08-1.11x at n = 256,
  0.96-0.97x (column-major) and 1.11x (row-major) at n = 512, 1.11-1.17x
  (column-major) and 1.19x (row-major) at n = 1024. V8
  spills the fused tile's registers (16 accumulators, 8 multipliers and 8
  column factors per `l`).
- **Verification tier**: transpose bit-identical; no-transpose backward error
  for nonzero results, zero results bit-identical (signs included).
  0 of 33,372 transpose calls of the ticket 0133 audit's case matrix
  (`bench/audit-0133/dsyr2k/conv/check.mjs`: every uplo, alpha {0, x}, beta
  {0, 1, x}, `N` in 0..33, 64, 129, `K` in 0..33 (64 at the larger sizes),
  5 layouts of `A`, `B` and `C` with NaN-poisoned padding; also with
  Inf/NaN in `A` and `B`, with `-0` in `C`, and with `K` in 255..700)
  differ from gfortran `DSYR2K` (`-O2 -ffp-contract=off`); on no-transpose,
  0 zero results differ in sign or in being zero, in every variant of the
  matrix. Pinned in CI by
  the Fortran `refOrder_*` cases in `test/test.strided.js` (transpose bit for
  bit; no-transpose within rounding error, zeros bit for bit, and the
  exact-arithmetic `refOrder_[ul]n_zsign` and `_tile_negzero` cases bit for
  bit) and gated against the preserved
  reference kernel over the FULL `C` storage, bit for bit for transpose and at
  rel. tol. `1e-14 * max(4, K)` for no-transpose, over 65340 cases spanning
  uplo/trans, col/row/general strides for `A`, `B`, and `C` independently,
  sizes 0..33 with `N != K`, and alpha/beta specials; `A` and `B` are
  additionally bit-compared before/after to prove they are never written
  (`bench/dsyr2k-opt/check.mjs`). Documented for users in the README (module
  JSDoc Notes, 'Known divergence from the reference implementation').
- **Measured**: 2.2-2.5x for col-major no-transpose, 4.2-4.4x for transpose
  modes, and 6.6-9.4x for row-major no-transpose (which has poor cache behavior
  in the reference kernel), at `n = k` in {256, 512}; 2.1-4.2x at `n = k = 128`.
  The optimized kernel reaches 7.2-8.4 GF/s against a 8.1-8.9 GF/s shipped
  register-tiled dgemm roofline on the same sizes (`bench/dsyr2k-opt/bench.mjs`).
- **Oracle preserved**: `bench/dsyr2k-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips, kept for non-finite input (ticket 0156)

For `trans = 'no-transpose'` the reference updates column `j` of `C` only when
`A(j,l)` and `B(j,l)` are not both zero
(`IF ((A(J,L).NE.ZERO) .OR. (B(J,L).NE.ZERO))`).
With finite data the skip changes only the sign of a zero (`x + 0*a` can turn a
`-0` into `+0`); the kernel forms a zero result again in the reference's order
with the skip (see above), so it matches. With an
infinity or NaN in `A` or `B` it decides the result: the reference leaves `C(i,j)`
finite where the tiled kernel would form `0*Inf = NaN`.

- The diagonal of `C` is accumulated first, before the tiles, with the same
  formula the fringe used (`C(j,j) += alpha*t`, `t = op(A)(j,:)·op(B)(j,:)`, added twice, once per pass), so
  results for finite data are bit-identical to the previous kernel and the tile
  fringes now stop short of the diagonal. `t` is not finite exactly when row `j`
  of op(A) or op(B) holds an infinity or NaN (or when `t` overflows), so this
  detects the inputs for which the skips matter at no extra cost (no separate
  scan of `A` and `B`).
- If some `t` is not finite (no-transpose), the off-diagonal part of the
  triangle is computed by a scalar reference-order path (`reference`) that has
  the reference's skips. The diagonal keeps the `alpha*t` form: for a row with an
  infinity or NaN it agrees with the reference (both Inf or both NaN); for a finite
  row it can differ from the reference's `sum(a*(alpha*b) + b*(alpha*a))` in the last bit
  (backward-error tier). A non-finite `alpha` runs the reference path for the
  whole triangle (the reference forms `TEMP = ALPHA*...` only for a nonzero
  multiplier).
- `trans = 'transpose'` has no skip in the reference (dot products).
- Tests: `skip_*` fixtures (bit patterns from the reference) in
  `test/test.strided.js`; the no-transpose signed-zero cases compare bit for bit.
- Measured (interleaved, median of 9, col-major upper, `n = k`): no-transpose and
  transpose both within noise or faster at n = 4..256 (0.82-0.98x, faster because the diagonal is now formed once instead of once per pass).
