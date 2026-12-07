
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
- **Measured**: 3.1-5.5x col-major and up to 9.9x row-major at
  `n` in {128, 256, 512} (`bench/dtrsm-opt/bench.mjs`). Sits below the dgemm
  roofline (5.2-5.4 vs 8.2 GF/s) because the sequential corner solves cannot
  be tiled; the tiled rectangle updates are what carry the win.
- **Oracle preserved**: `bench/dtrsm-opt/variants/v0-reference.js`.

---

## [SEMANTICS] base.js -- Zero skips not honored for non-finite input (ticket 0156)

The reference skips an update when the entry it multiplies by is zero
(`B(K,J)` on the left without a transpose, `A(K,J)`/`A(J,K)` on the right),
so `0*Inf` never forms. The blocked kernel always does the update: with an
Inf or NaN in `A`, `B` or `alpha` it can return NaN where the reference is
finite. Honoring the skips (a scan for non-finite input plus a reference-order
fallback) was built and measured: 7-35% slower at order 8, 1.5-3% at order
128, so it was not kept. The divergence is documented in the module JSDoc
(README "Known divergence from the reference implementation") and pinned by
the `zero skips` tests in `test/test.strided.js`, which accept NaN where the
reference is finite and require every other entry to match. The measured
implementation is recorded in ticket 0156.
