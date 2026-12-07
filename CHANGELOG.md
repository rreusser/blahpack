# Changelog

Changes to `@rreusser/blahpack` that a user of the package can see: a wrong
result fixed, an API changed, a routine added or removed. Changes to how the
project is built and checked are not listed. Newest first; versions follow
[Semantic Versioning](https://semver.org/). What belongs here and how to write
an entry: [docs/changelog.md](docs/changelog.md).

## [Unreleased]

### Fixed

- Every complex routine that takes the modulus of a complex number (the
  complex norms such as `zlange` and `zlanhe`, balancing, pivoting, and the
  eigenvalue and Schur routines): the modulus differed from the reference's
  in the last bit for about 5% of ordinary inputs, so results could differ in
  the last bit. The modulus now matches the reference bit for bit, and is
  `Infinity` when either part is infinite, even when the other is NaN.
- `zlahqr`, `zhgeqz` and `zlaesy`, and through them `zhseqr`, `zgees`,
  `zgeev`, `zgges`, `zggev` and `zggevx`: computed complex square roots and
  real-times-complex products without the sign of a zero imaginary part, so
  on real-valued matrices stored as complex they could return the conjugate
  Schur form, eigenvectors or rotations of the reference's (and differ in
  the last bit elsewhere). `zlaesy` also wrote zeros to `cs1` and `sn1` when
  the eigenvector norm is below its threshold, where the reference returns
  `sn1` and leaves `cs1` as given, and wrote `evscal` when `b` is zero, which
  the reference leaves as given.
- `zhetf2`, `zhetf2_rk` and `zhetf2_rook`, and through them `zhetrf`,
  `zhetrf_rk`, `zhetrf_rook` and the solvers built on them: for a 2×2 pivot
  used the modulus of the off-diagonal entry where the reference uses
  `DLAPY2`, so the factor could differ in the last bit.
- `zgttrf`, `zgtts2`, `zlatdf`, `zlahef`, `zlahef_rk` and `zlahef_rook`, and
  through them `zgttrs`, `zgtsvx`, `zgtcon`, `zgtrfs`, `ztgsy2`, `ztgsyl`,
  `ztgsna`, `zhetrf`, `zhetrf_rk`, `zhetrf_rook`, `zhesv` and `zhesvx`: divided
  complex numbers by squaring the divisor, so for matrices with entries near
  `1e160` they returned NaN, and near `1e-160` results that were wrong in the
  fourth digit, where the reference returns the solution. Complex divisions now
  match the reference bit for bit.
- `zhetrs`, `zhetrs2`, `zhetrs_3`, `zhetrs_rook` and `zhptrs`: ignored the
  imaginary part of the diagonal of a 2×2 pivot block, so with a factor whose
  diagonal is not exactly real the solution differed from the reference.
  Factors from `zhetrf` and `zhptrf` are unaffected.
- `zgtsv`: when no rows were interchanged at the last step, overwrote
  `DL(N-1)`, which the reference leaves as given.
- `ztrsm`: with `side = 'right'`, a non-unit diagonal and odd `M`, divided the
  last row of `B` by the diagonal where the reference multiplies by its
  reciprocal, so it differed in the last bit.
- `zlarfg`, `zlarfgp` and `zlaein`, and every routine that builds Householder
  reflectors with them (the complex QR, LQ, Hessenberg, bidiagonal and
  tridiagonal reductions): divided with a different algorithm from the
  reference's `ZLADIV`, so reflectors and eigenvectors could differ in the
  last bit.
- `zsptri`, `zsytri2x` and `zsytri_3x`, and through them `zsytri2` and
  `zsytri_3`: took a complex number divided by itself as exactly 1, so the
  inverse could differ from the reference in the last bit.
- `zlatdf`: with `ijob = 2` and a `Z` whose entries are near `1e200` or
  larger, returned finite `RHS` and `RDSUM` where the reference returns NaN.
- `zlarscl2`: dividing by a zero entry of `D` gave infinities where the
  reference gives NaN.
- `dsbgst`, and through it `dsbgv` and `dsbgvx`: with `uplo = 'upper'`,
  `kb >= 2` and `N` larger than about `4*ka`, rotated against the wrong column
  of `AB`, so the reduced matrix, `X`, and the eigenvalues and eigenvectors of
  the drivers were wrong.
- `dtrevc`: its underflow and overflow thresholds were `N` times too small, so
  for a `T` with entries near the underflow threshold (or eigenvectors near
  overflow) the eigenvectors differed from the reference.
- `zsytf2_rk`, and through it `zsytrf_rk`: after a 2×2 pivot, updated the
  rest of the matrix in a different order from the reference, so the factors
  differed in the last bits, and with off-diagonal entries near `1e300` entries
  of the factor underflowed to zero.
- The complex norms (`zlange`, `zlangb`, `zlangt`, `zlanhb`, `zlanhs`,
  `zlanht`, `zlansb`, `zlantb`, `zlantp`, `zlantr`) and the other routines
  that take the modulus of a complex number now compute it as the reference
  does. Results that were one ulp off now match; through the norm, `ztrsyl`
  with a nearly singular system (`info = 1`) could return a solution that
  differed from the reference by several percent.
