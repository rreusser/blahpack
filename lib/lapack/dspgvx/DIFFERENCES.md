# dspgvx: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IFAIL` (output, used when eigenvectors are computed) is 0-based, and the
reference's "none" value 0 becomes -1. Its values come from `dspevx`.

- **Reference**: if `INFO = 0`, the first `M` entries are 0; if eigenvectors
  failed to converge, `IFAIL(1..INFO)` hold their 1-based indices and the other
  entries are 0. When every eigenvalue is found by the QL/QR path, all `N`
  entries are set to 0.
- **JS**: the same entries, with 0-based indices and -1 where the reference
  stores 0. Sorting the eigenvalues permutes `IFAIL` along with them, as in the
  reference.
- **Example**: a 4x4 problem solved with `range = 'all'` and every eigenvector
  converged: reference `IFAIL = 0 0 0 0`, JS `IFAIL = [-1, -1, -1, -1]`. If
  inverse iteration failed for the second eigenvector only: reference
  `INFO = 1`, `IFAIL = 2 0 0 0`; JS `info = 1`, `IFAIL = [1, -1, -1, -1]`.
- For `N = 1` the reference does not write `IFAIL`, and neither does the JS.
- `INFO` keeps the reference's meaning (`1..N`: that many eigenvectors failed; `> N`: `B` is not positive definite). The scalar index arguments `il` and `iu`
  (`range = 'index'`) are 0-based: the reference's `IL`, `IU` minus 1.
