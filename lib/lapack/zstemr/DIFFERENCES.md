# zstemr: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISUPPZ` (output) | 1-based: eigenvector `i` is nonzero in rows `ISUPPZ(2i-1)` to `ISUPPZ(2i)` | 0-based: eigenvector `i` (0-based) is nonzero in rows `ISUPPZ[2i]` to `ISUPPZ[2i+1]` |

No entry means "none", so there is no -1 sentinel.

Example: the 2-by-2 matrix `[ 1, 0.5; 0.5, 3 ]`. Reference: `ISUPPZ = 1 2 1 2`.
JS: `ISUPPZ = [0,1,0,1]`.

The partitions of `IWORK` that hold `dlarre`'s `ISPLIT`, `IBLOCK` and
`INDEXW` (`IWORK(1:3N)`) hold 0-based values too, as those modules write them.
The scalar indices `il` and `iu` are 0-based: the reference's `IL`, `IU`
minus 1. `INFO` keeps the reference's values.

## [ARGUMENTS] Scalars and queries

- `M` is a length-1 `Int32Array` (`m`), and the in/out logical `TRYRAC` a
  length-1 `Uint8Array` (`tryrac`, nonzero for true), CONVENTIONS S10.
- There is no `LWORK`/`LIWORK` (CONVENTIONS W1), so the workspace query
  (`LWORK = -1` or `LIWORK = -1`) has no counterpart: the wrapper allocates a
  `null` workspace, and `WORK[0]`/`IWORK[0]` still receive the required
  lengths on exit. The column query `nzc = -1` is kept: the number of columns
  of `Z` needed goes to the real part of `Z[0]`.
- The `INFO = -14` check (`NZC` below the number of eigenvectors computed) is
  made by `strided.js`, which counts the eigenvalues in `(vl, vu]` with
  `dlarrc` as the reference does.
- At `N = 0` the reference stores `WORK(1) = LWMIN = 0` and
  `IWORK(1) = LIWMIN = 0`; the JS requires no workspace at `N = 0`
  (CONVENTIONS W3) and writes none.
