# zherk: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — 2x2 complex register-tiled kernel over the stored triangle

The reference (BLAS 3.12.1 `zherk.f`) computes the Hermitian rank-k update
`C := alpha*A*A^H + beta*C` (trans=N) or `C := alpha*A^H*A + beta*C` (trans=C)
with a beta-scaling pass over one triangle followed by a scalar rank-1 /
dot-product accumulation. Our `base.js` accumulates each `C(i,j)` of the stored
triangle in registers across the whole K loop using a **2x2 complex register
tile** (8 accumulator doubles — the settled complex level-3 tile geometry; see
`bench/zgemm-opt/GEOMETRY.md`). C is touched once per output cell and every A
load is reused across the tile.

- **Single general-stride path**: both trans modes and both layouts collapse
  into one kernel via effective strides `(ar, ak)` derived from the transpose
  flag. Conjugation folds into a hoisted `±1` sign flag on the imaginary lane
  (`csa` on the row operand, `csb` on the column operand) — never a per-element
  branch, never a separate mode kernel. The complex product is the faithful
  4-mul / 2-add form (no Gauss/Karatsuba). alpha and beta are real, so scaling
  is a single `alpha*acc + beta*Cold`.
- **Triangle restriction**: full 2x2 tiles cover only cells strictly off the
  diagonal; the diagonal-straddling fringe and the odd row/column remainders
  use scalar cells with exact triangle bounds. The opposite triangle of C is
  **never read or written** — the gate compares the full C storage, which
  proves this.
- **Real-diagonal preservation**: the diagonal of a Hermitian C is real by
  construction. Diagonal cells accumulate a real sum of squares and store
  `imag = 0`, **ignoring any stored imaginary part** on the diagonal — exactly
  reproducing the reference `DBLE(...)` semantics. The gate injects large
  garbage into the stored-diagonal imaginary parts of C to verify this. The
  `alpha==0` / (`K==0`, trans=N) fast path (scale the triangle by beta) preserves
  the same real-diagonal rule, and the degenerate no-op case `(alpha==0 || K==0) &&
  beta==1` returns C untouched, bit-for-bit with the reference.
- **Verification tier**: backward error (the tile reorders the K-summation; see
  `docs/optimization-policy.md`). Gated elementwise over the full C storage at
  relative tolerance `1e-13 * max(4, K)` across 21600 cases spanning both uplo,
  both trans (N: `A*A^H`, C: `A^H*A`), real alpha/beta in {0, 1, general},
  col/row/general strided+offset layouts for A and C independently, N/K spanning
  tile remainders (0,1,2,3,4,5,7,8,17,64), and garbage diagonal imaginary parts.
  Documented for users in the README (module JSDoc Notes, 'Known divergence
  from the reference implementation'); ticket 0133's audit (bench/audit-0133/)
  found it could be made exact and chose to document it instead.
- **Speedup**: consistent ~1.3–2.1x across sizes/uplo/trans, rising to ~6x for
  large row-major trans=N where the reference's column-strided access pattern is
  pathological (the tiled kernel is layout-robust at ~8.7 GF/s). Geomean 1.79x;
  measured in `bench/zherk-opt/bench.mjs`.
- **Oracle preserved**: `bench/zherk-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips, kept for non-finite input (ticket 0156)

For `trans = 'no-transpose'` the reference updates column `j` of `C` only
when `A(j,l)` is nonzero (`IF (A(J,L).NE.DCMPLX(ZERO))`, zherk.f loops 120
and 170). With finite data the skip changes only the sign of a zero, which the
backward-error tier does not promise. With an infinity or NaN in `A` it decides
the result: the reference leaves `C(i,j)` finite where the tiled kernel would
form `0*Inf = NaN`.

- The diagonal of `C` is computed first, in its own pass before the tiles,
  with the formula the fringe used (`alpha*t + beta*DBLE(C(j,j))`,
  `t = sum |op(A)(j,l)|^2`); the diagonal touches no other cell, so results
  for finite data are bit-identical to the previous kernel. `t` is not finite
  exactly when row `j` of op(A) holds an infinity or NaN (or `t` overflows),
  which detects the inputs for which the skips matter at no extra cost. The
  check runs before the diagonal cell is written.
- At the first such row `j` (no-transpose), the rest is computed by a scalar
  reference-order path (`reference`) with the reference's skips: every
  off-diagonal cell, and the diagonal cells from row `j` on (as
  `DBLE(C(j,j)) + DBLE(TEMP*A(j,l))`, so a row holding an infinity gives NaN
  in the reference-exact mode, as gfortran does). A non-finite `alpha` runs
  that path for the whole triangle (the reference forms
  `TEMP = ALPHA*DCONJG(A(J,L))` only for a nonzero `A(J,L)`).
- `trans = 'conjugate-transpose'` has no skip in the reference (dot
  products); unchanged.
- Tests: `skip_*` fixtures (bit patterns from the reference) in
  `test/test.strided.js`, bit for bit in the reference-exact mode; in the
  default mode the entries that an infinite `A(j,l)` reaches through
  `TEMP` are an infinity rather than the fixture's NaN (CONVENTIONS C6).
- Measured (interleaved, median of 9, col-major, `n = k`): no slower at
  n = 4..256 in either trans (0.86-1.01x).

## [FIDELITY] base.js -- K = 0 with trans = 'conjugate-transpose'

The reference returns early for `K = 0` only when `beta = 1`. Otherwise, with
`trans = 'conjugate-transpose'`, it still stores `ALPHA*TEMP + BETA*C` with
`TEMP = 0` (`ALPHA*0` on the diagonal): NaN for an infinite or NaN `alpha`,
and a zero's sign can change. The kernel used to scale `C` by `beta` for every
`K = 0`; it now does that only for `trans = 'no-transpose'` (where the
reference only scales) and runs the tiled path, whose accumulators are zero,
for `trans = 'conjugate-transpose'`. Tests: `k_zero_*` fixtures (alpha in
{Inf, NaN, -1}, beta in {0, 1, 0.5}, `C` holding -0, Inf and NaN).
