# Changelog

Changes to `@rreusser/blahpack` that a user of the package can see: a wrong
result fixed, an API changed, a routine added or removed. Changes to how the
project is built and checked are not listed. Newest first; versions follow
[Semantic Versioning](https://semver.org/). What belongs here and how to write
an entry: [docs/changelog.md](docs/changelog.md).

## [Unreleased]

### Fixed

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
