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
diagonal-straddling fringe and row/column remainders use reference-style
scalar loops with exact triangle bounds. Effective strides (`ar`, `ak`)
derived from the transpose flag cover both trans modes and both storage
layouts with a single kernel. The reference's `if (a !== 0.0)` skip-guards are
dropped inside the tiled loops (dgemm precedent); see the next section for
where they are kept. The opposite triangle of `C`
is never read or written.

- **Verification tier**: backward error (the tiles reorder summation; see
  `docs/optimization-policy.md`). Gated against the preserved reference
  kernel elementwise over the FULL `C` storage (which also proves the
  opposite triangle is untouched) at rel. tol. `1e-14 * max(4, K)` over
  21780 cases spanning uplo/trans, col/row/general strides for `A` and `C`
  independently, sizes 0..33 with `N != K`, and alpha/beta specials
  (`bench/dsyrk-opt/check.mjs`).
  Documented for users in the README (module JSDoc Notes, 'Known divergence
  from the reference implementation'); ticket 0133's audit (bench/audit-0133/)
  found it could be made exact and chose to document it instead.
- **Measured**: 2.6-5.4x for col-major and row-major transpose modes,
  11-19x for row-major no-transpose (which has poor cache behavior in the
  reference kernel), at `n = k` in {128, 256, 512}; within ~10% of the
  shipped register-tiled dgemm roofline at `n = 512`
  (`bench/dsyrk-opt/bench.mjs`).
- **Oracle preserved**: `bench/dsyrk-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips, kept for non-finite input (ticket 0156)

For `trans = 'no-transpose'` the reference updates column `j` of `C` only when
`A(j,l)` is nonzero (`IF (A(J,L).NE.ZERO)`).
With finite data the skip changes only the sign of a zero (`x + 0*a` can turn a
`-0` into `+0`), which the backward-error tier does not promise. With an
infinity or NaN in `A` it decides the result: the reference leaves `C(i,j)`
finite where the tiled kernel would form `0*Inf = NaN`.

- The diagonal of `C` is accumulated first, before the tiles, with the same
  formula the fringe used (`C(j,j) += alpha*t`, `t = op(A)(j,:)·op(A)(j,:)`), so
  results for finite data are bit-identical to the previous kernel and the tile
  fringes now stop short of the diagonal. `t` is not finite exactly when row `j`
  of op(A) holds an infinity or NaN (or when `t` overflows), so this
  detects the inputs for which the skips matter at no extra cost (no separate
  scan of `A`).
- If some `t` is not finite (no-transpose), the off-diagonal part of the
  triangle is computed by a scalar reference-order path (`reference`) that has
  the reference's skips. The diagonal keeps the `alpha*t` form: for a row with an
  infinity or NaN it agrees with the reference (both Inf or both NaN); for a finite
  row it can differ from the reference's `sum(alpha*a*a)` in the last bit
  (backward-error tier). A non-finite `alpha` runs the reference path for the
  whole triangle (the reference forms `TEMP = ALPHA*...` only for a nonzero
  multiplier).
- `trans = 'transpose'` has no skip in the reference (dot products); unchanged.
- Tests: `skip_*` fixtures (bit patterns from the reference) in
  `test/test.strided.js`; the signed-zero cases compare by value.
- Measured (interleaved, median of 9, col-major upper, `n = k`): no-transpose and
  transpose both within noise or faster at n = 4..256 (0.95-0.99x).
