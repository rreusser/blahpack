# zherk: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — 2x2 complex register-tiled kernel over the stored triangle

The reference (BLAS 3.12.1 `zherk.f`) computes the Hermitian rank-k update
`C := alpha*A*A^H + beta*C` (trans=N) or `C := alpha*A^H*A + beta*C` (trans=C)
with scalar loops. Our `base.js` computes the cells of the stored triangle in
**2x2 complex register tiles** (8 accumulator doubles — the settled complex
level-3 tile geometry; see `bench/zgemm-opt/GEOMETRY.md`), keeping the
reference's order of operations for every element of C:

- **trans=N** (axpy form): for each pair of columns `j, j+1`, the diagonal
  block first (`C(j,j)`, `C(j+1,j+1)` and the cell between them), then the
  tiles. Each cell starts from `beta*C` (the reference's beta pass: zero for
  `beta = 0`, `DBLE` on the diagonal) and adds `TEMP*A(i,l)`,
  `TEMP = alpha*DCONJG(A(j,l))`, for `l` in order; the diagonal adds
  `DBLE(TEMP*A(j,l))`. `TEMP` for the two columns is precomputed per strip of
  256 values of `l` into a fixed module-level buffer (`W`, not problem-sized);
  a tile's accumulators are stored between strips, which changes no bits.
- **trans=C** (dot form): each cell accumulates `sum conj(A(l,i))*A(l,j)`
  from zero across the whole K loop, then stores `alpha*TEMP + beta*C`
  (`alpha*TEMP` for `beta = 0`); the diagonal is
  `alpha*sum(re^2 + im^2) + beta*DBLE(C(j,j))` with imag 0.
- Both layouts: effective strides; the conjugation is a hoisted `±1` sign
  flag on the imaginary lane (trans=C). The complex product is the faithful
  4-mul / 2-add form (no Gauss/Karatsuba).
- **Triangle restriction**: full 2x2 tiles cover only cells strictly off the
  diagonal; the diagonal block and the odd row/column remainders use scalar
  cells. The opposite triangle of C is **never read or written**.
- **Real diagonal**: diagonal cells store `imag = 0`, ignoring any stored
  imaginary part (reference `DBLE` semantics), including the `alpha==0` /
  (`K==0`, trans=N) scale-only path; `(alpha==0 || K==0) && beta==1` returns
  C untouched.
- **Verification tier**: bit-identical to the reference on both branches in
  the reference-exact mode (ticket 0133; in the default mode `lib/mixed.js`
  forms `alpha*conj(A(j,l))` and `beta*C` componentwise, which can change only
  the sign of a zero, CONVENTIONS C6). Pinned by the `refOrder_*` Fortran
  fixtures (both uplo and trans, odd/even sizes, K-strip boundaries at
  K = 257 and 300, zero-heavy data with `-0` in A and C), each run in
  column-major, row-major, reversed and general-stride storage of the same
  logical matrices.
- **Speedup**: ~1.3–2.1x across sizes/uplo/trans against the reference loop
  order, more for large row-major trans=N (`bench/zherk-opt/bench.mjs`).
- **Oracle preserved**: `bench/zherk-opt/variants/v0-reference.js`.

---

## [FIDELITY] base.js -- the reference's zero skips (ticket 0156)

For `trans = 'no-transpose'` the reference updates column `j` of `C` only
when `A(j,l)` is nonzero (`IF (A(J,L).NE.DCMPLX(ZERO))`, zherk.f loops 120
and 170).

- With finite data the skipped term would add a zero, which can change only
  the sign of a zero result. The tiled path adds it and then recomputes, with
  the skips, any cell (and the diagonal entries) whose result is zero.
- With an infinity or NaN in `A` the skip decides the result: the reference
  leaves `C(i,j)` finite where the tiled kernel would form `0*Inf = NaN`. Each
  column pair's diagonal block is computed before its tiles; a diagonal that
  is not finite flags an infinity or NaN in that pair's rows of `A`. The
  pairs go left to right (upper) or right to left (lower), so every row of
  `A` a pair's cells use has been checked. At the first such pair, the
  remaining columns take a scalar reference-order path (`reference`) with
  the reference's skips. A non-finite `alpha` runs that path for the whole
  triangle (the reference forms `TEMP = ALPHA*DCONJG(A(J,L))` only for a
  nonzero `A(J,L)`).
- `trans = 'conjugate-transpose'` has no skip in the reference (dot
  products).
- Tests: `skip_*` fixtures (bit patterns from the reference) and
  `refOrder_*_zeros_*` in `test/test.strided.js`, bit for bit in the
  reference-exact mode; in the default mode the entries that an infinite
  `A(j,l)` reaches through `TEMP` are an infinity rather than the fixture's
  NaN (CONVENTIONS C6).

## [FIDELITY] base.js -- K = 0 with trans = 'conjugate-transpose'

The reference returns early for `K = 0` only when `beta = 1`. Otherwise, with
`trans = 'conjugate-transpose'`, it still stores `ALPHA*TEMP + BETA*C` with
`TEMP = 0` (`ALPHA*0` on the diagonal): NaN for an infinite or NaN `alpha`,
and a zero's sign can change. The kernel used to scale `C` by `beta` for every
`K = 0`; it now does that only for `trans = 'no-transpose'` (where the
reference only scales) and runs the tiled path, whose accumulators are zero,
for `trans = 'conjugate-transpose'`. Tests: `k_zero_*` fixtures (alpha in
{Inf, NaN, -1}, beta in {0, 1, 0.5}, `C` holding -0, Inf and NaN).
