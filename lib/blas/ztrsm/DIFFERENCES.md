# ztrsm: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — blocked substitution with a 2x2 complex update tile

The reference (BLAS 3.12.1 `ztrsm.f`) solves `op(A)*X = alpha*B` /
`X*op(A) = alpha*B` in place with column-at-a-time complex substitution,
applying the rank update as a sequence of complex AXPYs. Our `base.js` folds
all twelve `(side, uplo, transa)` structural combinations into a single
upper-triangular backward substitution via effective strides plus a
conjugation sign `cs`:

- `side='right'` transposes the whole problem
  (`X*op(A) = alpha*B` ⇔ `op(A)^T*X^T = alpha*B^T`);
- `transa` swaps A's strides, and `transa='conjugate-transpose'` sets `cs=-1`
  so A is read conjugated (the effective operator is `A**H` on the left or
  `conj(A)` on the right);
- an effectively lower-triangular system is index-reversed into an upper one
  by negating strides and shifting offsets.

Rows are solved in 2-row blocks from the bottom up; for each block and each
pair of columns of B the update sum over already-solved rows is accumulated
gemm-style in complex registers (a 2x2 complex tile = 8 accumulator doubles,
under V8's ~16-f64 spill budget — a 4x4 complex tile would be 32 doubles and
spill), then the 2x2 triangular corner is solved in reference order (bottom
row first). This mirrors the shipped real `dtrsm` optimization; the sequential
corner solves are left scalar, which is the structural cap on the achievable
speedup.

- **Verification tier**: backward error (the blocked update reorders the
  summation; see `docs/optimization-policy.md`). Gated elementwise over the
  full B storage against the preserved reference kernel at relative tolerance
  `1e-12 * max(4, M, N)` across 14 496 cases in `bench/ztrsm-opt/check.mjs`,
  spanning all `side` × `uplo` × `transa ∈ {N, T, C}` × `diag` combinations,
  complex `alpha ∈ {0, 1, general}`, col/row/general/negative strides and
  offsets for both A and B, and M/N spanning the tile remainders
  (0, 1, 2, 3, 4, 5, 7, 8, 17, 64).
  Documented for users in the README (module JSDoc Notes, 'Known divergence
  from the reference implementation'); ticket 0133's audit (bench/audit-0133/)
  found it could be made exact and chose to document it instead.
- **Corner complex-division faithfulness**: the corner divisions use the
  reference's Smith-formula complex division (identical to `cmplx.divAt`). For
  `side='left'` the corner divides the solved value by the diagonal directly,
  exactly as the reference does; for `side='right'` it multiplies by the
  reciprocal `1/A(j,j)` (computed once per diagonal via the same Smith
  formula), exactly as the reference does for that orientation. No division is
  rewritten as a reciprocal multiply, and no reciprocal multiply is rewritten
  as a division — each orientation keeps the reference's own corner form. The
  only per-element rounding change is the reordering of the update summation
  (the backward-error tier).
- **Exact special paths**: the `alpha == 0` early-out zeros B with the
  reference's loop and is bit-exact; the unit diagonal is never read when
  `diag='unit'` (the diagonal is NaN-poisoned in the gate to prove it); only
  the stored triangle of A is read and A is never written (bit-compared
  before/after in the gate).
- **Speedup**: ~1.2–4.0x across combos (≈5–6.3 GF/s vs the reference's
  ≈3.5–4.4 GF/s), at or above the shipped `zgemm` roofline; measured in
  `bench/ztrsm-opt/bench.mjs`. Best on col-major left/no-transpose and
  row-major left (up to ~4x at n=512); smallest on the right-side cases whose
  reference baseline was already fastest.
- **Oracle preserved**: `bench/ztrsm-opt/variants/v0-reference.js`.

## [FIDELITY] base.js — the reference's zero and one skips, kept for non-finite input (ticket 0156)

The reference skips an update whose multiplier is (0,0): `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the division by `A(K,K)` is inside the skip),
`IF (A(K,J).NE.ZERO)` on the right; and it scales `B` by alpha only when
`ALPHA.NE.ONE` (except on the left with a transpose, `TEMP = ALPHA*B(I,J)`).
The tiled kernel multiplies anyway. With finite data that changes only the
sign of a zero, which the backward-error tier does not promise. With an Inf or
NaN it decides the result: `0*Inf = NaN`, and `(1,0)*(Inf,0) = (Inf,NaN)`
where the reference keeps `(Inf,0)`.

- The alpha skip is kept in the tiled path itself: with `alpha = (1,0)` (and
  not left-transposed) the corner solves use `B` unscaled, exactly as the
  reference does. This is a per-corner branch on a loop invariant.
- A call runs a scalar reference-order path (`referenceOrder`, the preserved
  oracle with the reference's skips) when the zero skips can matter: a
  non-finite alpha; an Inf or NaN part or a (0,0) on a non-unit diagonal; on
  the right, an Inf or NaN part in the strict triangle of A, or a (0,0) there
  together with an Inf or NaN part in `B`; on the left, a non-finite result in
  the first column block solved.
- The non-unit diagonal is scanned up front at every order (`badDiagonal`,
  without branches): `B / Inf` is a finite (0,0), which no later check sees.
- On the right, A's strict triangle is scanned up front (`triangleState`,
  without branches), and `B` only when it holds a (0,0).
- On the left nothing else is scanned up front: the first column block solved
  reads the whole strict triangle, and an Inf or NaN there or in the block's
  input always reaches its result. The block's input is saved; a non-finite result restores it and runs
  the reference order. An Inf or NaN in a later column of `B` stays on the
  tiled path, which agrees with the reference except in rounding.
- The scan for Inf or NaN sums `0*x` (a zero, or NaN for Inf or NaN), so it is
  exact and independent of the order it visits entries in.
- Not detected: an overflow to Inf inside a right-side solve with finite data
  and a (0,0) in A (the input is finite: the backward-error tier).
- Tests: `nonfinite_*`, `zero_diag_*`, `b_inf_*`, `alpha_inf_*`, `diag_inf_*`,
  `diag_ninf_*` (order 5, every
  `side x uplo x transa x diag`, four storage layouts with the unread triangle
  NaN-poisoned) and `big_*` (order 17) fixtures, bit patterns from the
  reference, compared bit for bit in `test/test.strided.js`; the `b_inf` left
  cases take the tiled path and compare NaN/Inf positions exactly, finite
  values to rounding. `big_zero_*` (right side, one (0,0) at an edge of the
  strict triangle next to an Inf in `B`) and `big_*_n1` (one column, the
  remainder path's check) pin the scans' coverage; `big_diag_inf_*` and
  `big_diag_ninf_*` (Inf or -Inf on the diagonal, every side, uplo and transa)
  pin the diagonal scan.
  The test `the result does not depend on storage of A that is not
  referenced` fills A's padding and unit diagonal with NaN, (0,0) or finite
  values and requires the same bits, so the scans read nothing outside the
  triangle.
- Measured against the first version of this fallback (finite random data,
  M = N = n, one process per variant and order, interleaved, median of 9):
  n = 8, 16 and 128 within +1% on the left (the diagonal scan) and 0-5% faster
  on the right; with M = 1 or 4 and N = 128 the right side is 5-9% faster.