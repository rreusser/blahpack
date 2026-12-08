# zher2k: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — 2x2 complex register tiles in the reference's order

The reference (BLAS 3.12.1 `zher2k.f`) computes the Hermitian rank-2k update
`C := alpha*A*B^H + conj(alpha)*B*A^H + beta*C` (trans=N) or
`C := alpha*A^H*B + conj(alpha)*B^H*A + beta*C` (trans=C), beta REAL, over one
triangle of C, with a beta-scaling pass followed by rank-1 (trans=N) or
dot-product (trans=C) accumulation. Our `base.js` keeps every operation the
reference applies to each entry of C, in the reference's order, and changes
only the memory walk:

- **trans='no-transpose'**: below N = 28 (the measured crossover), the
  reference's loop (`small`). From N = 28 up (`notrans`): the beta pass, then
  the diagonal in the reference's order, then the off-diagonal entries in
  **2x2 complex register tiles**. A tile's four entries start from C and, at
  each step `l`, add `A(i,l)*TEMP1(j)` and then `B(i,l)*TEMP2(j)`, exactly as
  the reference's `C(I,J) = C(I,J) + A(I,L)*TEMP1 + B(I,L)*TEMP2`. TEMP1 and
  TEMP2 of the two columns are formed once per strip of 256 steps into a
  fixed 2048-double module-level buffer (not workspace; no per-call
  allocation). Odd remainders use the reference's column loop (`column`).
- **The reference's skip** of a step whose `A(j,l)` and `B(j,l)` are both
  zero is honored: a strip in which either column of a tile pair has such a
  step takes the reference's column loop for that pair (adding a zero product
  can turn a `-0` in C into `+0`). A non-finite diagonal result (an Inf or NaN
  in A, B or C, or an overflow) or a non-finite alpha sends the off-diagonal
  entries through the reference's column loop as well, so Inf and NaN
  propagate exactly as in the reference.
- **trans='conjugate-transpose'** (`ctrans`): a 2x2 tile holding the
  reference's two sums `TEMP1 = sum conj(A(l,i))*B(l,j)` and
  `TEMP2 = sum conj(B(l,i))*A(l,j)` for its four entries (16 doubles), from
  zero with `l` in order; then the reference's epilogue,
  `( beta*C(i,j) + alpha*TEMP1 ) + conj(alpha)*TEMP2` (real part only on the
  diagonal). Remainders use the same sums one entry at a time.
- **Faithful complex product**: 4-mul / 2-add form only (no Gauss/Karatsuba).
  `beta*C` goes through `lib/mixed.js` (CONVENTIONS C6).
- **Real-diagonal preservation**: the diagonal's imaginary part is stored as
  zero and any stored imaginary part is ignored (reference `DBLE`). The
  `alpha==0` (and `K==0` with trans=N) path scales the triangle by beta; with
  `K==0`, trans=C and a nonzero alpha the reference still forms
  `beta*C + alpha*0 + conj(alpha)*0`, and so does `base.js`.
- **Triangle restriction**: the opposite triangle of C is never read or
  written.
- **Verification tier**: bit-identical. Both trans, both uplo and every layout
  of A, B and C (column-major, row-major, negative and general strides) match
  gfortran's zher2k (`-O2 -ffp-contract=off -march=armv8-a`) bit for bit in
  the exact mode (`bin/exact-mode.mjs`); in the default mode only the sign of
  a zero from `beta*C` can differ (C6). Pinned by the `refOrder_*` Fortran
  fixture cases (`test/fortran/test_zher2k.f90`, run in four layouts in
  `test/test.strided.js`, including zero-pair skips with `-0` in C, Inf/NaN in
  A, B and alpha, and a strip boundary), and bit for bit against the preserved
  reference kernel in `bench/zher2k-opt/check.mjs`. Ticket 0133's audit
  (`bench/audit-0133/zher2k.md`) found the reference order costs nothing
  measurable at large sizes.
- **Speedup** vs. the previous (reordered) kernel, col-major, K = N: trans=N
  0.81-0.87x the time at N = 512 (0.25x row-major) and 0.82-0.86x at 64;
  trans=C 0.77-0.91x at 512; about 1.1-1.17x slower at N = 8 trans=N.
- **Oracle preserved**: `bench/zher2k-opt/variants/v0-reference.js`.
