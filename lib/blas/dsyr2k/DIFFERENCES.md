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

- **Verification tier**: backward error (the tiles reorder summation, and the
  two products are summed in sequence rather than pairwise per `l`; see
  `docs/optimization-policy.md`). Gated against the preserved reference kernel
  elementwise over the FULL `C` storage (which also proves the opposite
  triangle is untouched) at rel. tol. `1e-14 * max(4, K)` over 65340 cases
  spanning uplo/trans, col/row/general strides for `A`, `B`, and `C`
  independently, sizes 0..33 with `N != K`, and alpha/beta specials; `A` and
  `B` are additionally bit-compared before/after to prove they are never
  written (`bench/dsyr2k-opt/check.mjs`).
  Documented for users in the README (module JSDoc Notes, 'Known divergence
  from the reference implementation'); ticket 0133's audit (bench/audit-0133/)
  found it could be made exact and chose to document it instead.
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
`-0` into `+0`), which the backward-error tier does not promise. With an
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
- `trans = 'transpose'` has no skip in the reference (dot products); unchanged.
- Tests: `skip_*` fixtures (bit patterns from the reference) in
  `test/test.strided.js`; the signed-zero cases compare by value.
- Measured (interleaved, median of 9, col-major upper, `n = k`): no-transpose and
  transpose both within noise or faster at n = 4..256 (0.82-0.98x, faster because the diagonal is now formed once instead of once per pass).
