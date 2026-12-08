
---

## [OPTIMIZATION] base.js -- 4x4 register-tiled in-place triangular multiply

The reference (BLAS 3.12.1 `dtrmm.f`) updates `B` with scalar rank-1 sweeps.
Our `base.js` caches the 4x4 diagonal corner of `B` in registers before
overwriting it, then splits each block's K-loop into that scalar triangular
corner (honoring `diag`) plus a dense dgemm-style 4x4 register tile for the
uniform part. Effective strides fold the `(side, uplo, transa)` cases
together, so one kernel covers all 16 combinations in both storage layouts.
The reference's `if (b !== 0.0)` skip-guards are dropped inside the tiled
loops (dgemm precedent) for finite input; non-finite input keeps them (see
the FIDELITY section below). Tiles are processed in an order that preserves
the reference's in-place dataflow: every `B` value is read before it is
overwritten. `diag = 'unit'` never reads A's diagonal; A is never written.

- **Verification tier**: backward error (the tiles reorder summation; see
  `docs/optimization-policy.md`). Gated against the preserved reference
  kernel elementwise over the full `B` storage, plus a bit-identity check
  that `A` is never modified, over 26496 cases spanning all 16
  `side x uplo x transa x diag` combos, col/row/general strides for `A` and
  `B`, and sizes 0..33 with `M != N` (`bench/dtrmm-opt/check.mjs`).
  Documented for users in the README (module JSDoc Notes, 'Known divergence
  from the reference implementation'); ticket 0133's audit (bench/audit-0133/)
  found it could be made exact and chose to document it instead.
- **Measured**: 4.7-6.3x col-major and up to 13.5x row-major at
  `n` in {128, 256, 512}; reaches the shipped register-tiled dgemm roofline
  (8.1 vs 8.0 GF/s at n=512) (`bench/dtrmm-opt/bench.mjs`).
- **Oracle preserved**: `bench/dtrmm-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips, kept for non-finite input (ticket 0156)

The reference skips an update whose multiplier is zero: `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the product by `A(K,K)` is inside the skip),
`IF (A(K,J).NE.ZERO)` on the right. The tiled kernel above drops the guards.
With finite data that changes only the sign of a zero, which the
backward-error tier does not promise. With an Inf or NaN it decides the
result: the reference leaves `B` finite where the tiled kernel forms
`0*Inf = NaN`.

- A call runs a scalar reference-order path (`referenceOrder`, the preserved
  oracle with the reference's skips) when the skips can matter: a non-finite
  `alpha`; an Inf or NaN in the part of A that is read; on the right, a zero
  in A's strict triangle together with an Inf or NaN in `B`. Otherwise the
  tiled path's result equals the reference's up to rounding and the sign of
  a zero. (The tiled kernel reads `B` before overwriting it in an order that
  does not let a first block see all of A, so A is scanned up front: sums
  along the contiguous direction, plus reciprocal sums for zeros on the
  right, and `B` is scanned only when A has a zero.)
- Tests: `nonfinite_*`, `b_inf_*`, `alpha_inf_*` fixtures (order 5, every
  `side x uplo x transa x diag`, four storage layouts with the unread triangle
  NaN-poisoned), bit patterns from the reference, compared bit for bit in
  `test/test.strided.js`; the `b_inf` left cases take the tiled path and
  compare NaN/Inf positions exactly, finite values to rounding. The
  `finite_b_right_*` fixtures (M = 3, finite B, zeros in A) take the tiled
  path after the B scan: within rounding of the reference, and bit-identical
  across four B layouts with NaN or finite padding around B.
- Measured (finite random data, M = N = n, one process per variant, warmed
  up, median of 7): n = 8 +35%, n = 16 +16%; n = 128 +1.4-1.5% right,
  +2.5-3% left; n = 256 +0.7-2%; n = 512 +1-2.5%. The scan's arithmetic is
  about 1% at n = 128 (a second scan in the same call adds 1%); the rest is
  the first pass over A, which the tiled kernel would otherwise overlap with
  its multiply-adds. More accumulators do not change it. With zeros in A's
  strict triangle the right side also scans `B`: +3.4-4.3% at n = 128, +2% at
  n = 256.
