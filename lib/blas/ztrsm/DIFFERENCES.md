# ztrsm: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — blocked substitution in the reference's order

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

Rows are solved in 2-row blocks from the bottom up, two columns of B at a
time. Each entry starts from `alpha*b` (or `b`) and subtracts one term at a
time from the far end toward the diagonal, the reference's per-element order,
then the 2x2 corner is solved. With `side='right'` and a transpose the solve
uses the unscaled B and the solved block is scaled by alpha afterwards, as the
reference does (`IF (ALPHA.NE.ONE) B(I,K) = ALPHA*B(I,K)` after column K).

- **Verification tier: bit-identical** (ticket 0133) on every branch except
  two, signed zeros included: 0 of 15984 column-major cases differ from
  gfortran (`-O2 -ffp-contract=off -march=armv8-a`) on those 18 of the 24
  `side x uplo x transa x diag` branches, with random data and with exact
  `+-0` entries (`bench/audit-0133/common/check.mjs`, `ZEROS=1`), and 0 of
  79920 layout cases (row-major, negative and general strides, padding)
  differ from the preserved reference kernel. Pinned by the `refOrder_*`
  fixtures in `test/test.strided.js` (every branch, four layouts, `zeros`
  and `real` cases whose zero signs the reference's skips decide) and by
  `bench/ztrsm-opt/check.mjs`, which compares the shipped kernel with
  `v0-reference.js` bit for bit on those branches.
- **Remaining divergence: backward-error tier on (left, lower,
  transpose/conjugate-transpose) and (right, lower, no-transpose).** These
  fold to the branches whose reference order sums outward from the diagonal:
  row `i` starts with the term of row `i+1`, so a row cannot start before the
  next one is solved, and the reference order admits only a one-row kernel.
  The kernel keeps its 2x2 tile there (each update summed from zero toward
  the far end, then subtracted from `alpha*b`). Measured against that, the
  reference order with a 1x4 complex row kernel costs, at n = 512
  (`bench/audit-0133/ztrsm/proto.js`, interleaved processes, median of 7):
  LLT 3.4% / 7.6% (column- / row-major), LLC 3.5% / 5.3%, RLN 6.4% / 4.2%; at
  n = 1024 LLT 7.4%, RLN 3.8%. 1x6 and 1x8 row kernels, a 2x unrolled l loop,
  the kernel in its own function and packing the solved rows contiguously
  were all slower or no better. The divergence is rounding only: the order
  of a sum also decides the sign of a zero result, so these branches save
  each block's input as the tile reads it, flag a zero part as it writes,
  and solve a flagged block again in the reference order (`referenceOrder`
  on the block's columns, left, or rows, right). With `ZEROS=1` 0 of 7992
  cases on these six branches differ from gfortran in the sign of a zero
  result or in which results are zero (`conv/zsign.mjs`); before, 11 did.
  This costs, against the tile alone, 2-3% (LLT/LLC) and 9-12% (RLN) at
  n = 8, about 2% at n = 64 and at most 1.8% at n = 512
  (`conv/timing.txt`). Gated against `v0-reference.js` at a relative
  tolerance `1e-12 * max(4, M, N)` in `bench/ztrsm-opt/check.mjs`; the
  `refOrder_*` fixtures of these branches (`lltn_zeros`, `llcu_zeros`,
  `rlnn_zeros`, `lltu_real`, `llcn_real`, `rlnu_real` pin
  reference-determined `-0` and `+0` results) must give the reference's
  zeros, signs included, other entries within `1e-13` of the largest, and
  every layout the column-major bits.
- **Zero skips with finite data**: the reference skips a (0,0) multiplier
  (`IF (B(K,J).NE.ZERO)` on the left with no transpose, with the division
  inside the skip; `IF (A(K,J).NE.ZERO)` on the right). With finite data a
  skipped term adds a zero, which can change only the sign of a zero part of
  a result. On the left with no transpose, the tile checks each solved pair
  for a (0,0) before storing it; from the first one, the two columns are
  finished with the reference's loop and its skips (`finishColumn`). On the
  right, when A's strict triangle holds a (0,0), each column block's input is
  saved and, if its result holds a zero part, the block is solved again in
  the reference order (`referenceOrder` on the sub-block); the outward
  branches do this for every block (above). A left transposed solve has no such skip.
- **Corner complex-division faithfulness**: the corner divisions use the
  reference's Smith-formula complex division (`cmplx.divTo`). For
  `side='left'` the corner divides the solved value by the diagonal directly;
  for `side='right'` it multiplies by the reciprocal `1/A(j,j)`, exactly as
  the reference does for each orientation.
- **Exact special paths**: the `alpha == 0` early-out zeros B with the
  reference's loop; the unit diagonal is never read when `diag='unit'`; only
  the stored triangle of A is read and A is never written (bit-compared
  before/after in the gate).
- **Timing against the previous (reordered) kernel**
  (`bench/audit-0133/ztrsm/conv/timing.txt`; interleaved processes, M = N = n,
  non-unit, alpha = 0.7+0.3i, on a machine shared with other benchmarks): at
  n = 64 every converted branch is within 1.5% except (right, transpose),
  which pays the reference's separate alpha pass (+4%); at n = 512 the
  converted branches measured 0.90-1.02 (minimum of 5 runs; medians were
  noisier). At n = 8 left no-transpose costs 6-10% (the zero checks) and
  (right, transpose) 15-17% (the alpha pass).
- **Oracle preserved**: `bench/ztrsm-opt/variants/v0-reference.js`.

## [FIDELITY] base.js — the reference's zero and one skips, kept for non-finite input (ticket 0156)

The reference skips an update whose multiplier is (0,0): `IF (B(K,J).NE.ZERO)`
on the left with no transpose (the division by `A(K,K)` is inside the skip),
`IF (A(K,J).NE.ZERO)` on the right; and it scales `B` by alpha only when
`ALPHA.NE.ONE` (except on the left with a transpose, `TEMP = ALPHA*B(I,J)`).
The tiled kernel multiplies anyway. With finite data that changes only the
sign of a zero part, which the zero checks above restore. With an Inf or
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