# dsymv: Differences from Reference

Deviations of our translation (`lib/blas/dsymv/`) from a direct
rendering of the BLAS 3.12.1 reference (`dsymv.f`).

---

## [OPTIMIZATION] base.js -- Four-wide register blocking in the reference's order

The reference (BLAS 3.12.1 `dsymv.f`) has separate upper/lower column loops
whose inner stride is whatever the storage order dictates. Our `base.js`
keeps the reference's order of operations for every element of y, with
`t(j) = alpha*x(j)`:

- upper: `y(i) = ((y(i) + t(i)*A(i,i)) + alpha*s(i)) + t(i+1)*A(i,i+1) + ...`,
  with `s(i) = A(1,i)*x(1) + ... + A(i-1,i)*x(i-1)` summed from zero;
- lower: `y(i) = ((y(i) + t(1)*A(i,1)) + ... + t(i)*A(i,i)) + alpha*s(i)`,
  with `s(i) = A(i+1,i)*x(i+1) + ... + A(N,i)*x(N)` summed from zero.

When A's columns have the smaller stride (and for N < 128), it walks the
stored triangle down four columns per pass: a fused four-column sweep over
the rectangular part (four register accumulators for the column sums, the
four column terms added to y left to right), scalar code for the 4x4
diagonal corner, and a scalar remainder for the trailing `N % 4` columns.
Otherwise (row-major A, N >= 128) it walks four rows per pass along A's
rows, one strip of up to 512 columns at a time, keeping the strip's column
sums in a fixed module-level buffer (`STRIP`, not problem-sized) and
carrying each element of y from strip to strip; walking the large stride
instead is about 2.3x slower at n = 2048. Only the stored triangle is ever
read.

- **Verification tier**: bit-identical to the reference for both `uplo`
  values in every layout (ticket 0133). Pinned by the `refOrder_*` Fortran
  fixtures (column-major, row-major, general strides and a negative column
  stride; negative vector strides; the row walk at N = 130 and strip
  boundaries at N = 517 and 1030), the layout-invariance fuzz in
  `test/test.validate.js`, and gated bit for bit against the preserved
  reference kernel over 3120 cases (`bench/dsymv-opt/check.mjs`).
- **Measured**: 2.1-2.5x at n=512 and n=2048 col-major, 2.2-5.7x row-major,
  both `uplo` values, against the preserved reference kernel
  (`bench/audit-0133/dsymv/conv/bench-all.mjs`).
- **Oracle preserved**: `bench/dsymv-opt/variants/v0-reference.js`.
