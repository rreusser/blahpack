# dstemr: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISUPPZ` (output) | 1-based: eigenvector `i` is nonzero in rows `ISUPPZ(2i-1)` to `ISUPPZ(2i)` | 0-based: eigenvector `i` (0-based) is nonzero in rows `ISUPPZ[2i]` to `ISUPPZ[2i+1]` |

No entry means "none", so there is no -1 sentinel.

Example: the 2-by-2 matrix `[ 1, 0.5; 0.5, 3 ]`, all eigenvectors. Reference:
`ISUPPZ = 1 2 1 2`. JS: `ISUPPZ = [0,1,0,1]`.

The scalar indices `il` and `iu` are 0-based: the reference's `IL`, `IU`
minus 1. `INFO` keeps the reference's values.

## Workspace query and argument checks

- There is no `LWORK`/`LIWORK` (CONVENTIONS W1), so the reference's
  `LWORK = -1` / `LIWORK = -1` workspace query has no counterpart; the
  minimum lengths (`18*N`/`10*N` with eigenvectors, `12*N`/`8*N` without)
  are documented, enforced by `strided.js`, and written to `WORK[offsetWork]`
  and `IWORK[offsetIWork]` on exit, as the reference does.
- The `Z`-column query `nzc = -1` is kept: the minimum number of columns is
  written to the first element of `Z`.
- The reference's `INFO = -14` (`NZC` smaller than the number of eigenvectors
  wanted) is a `RangeError` thrown by `strided.js`, which computes that number
  as the reference does (with `dlarrc` for `range = 'value'`).
- `tryrac` is a length-1 `Uint8Array` (in/out logical) and `m` a length-1
  `Int32Array` (CONVENTIONS S10).

## The TRYRAC refinement loop with no eigenvalues

With `M = 0` the reference loops `DO JBLK = 1, IBLOCK(M)`, reading
`IWORK(IINDBL-1)`, an entry it never set. Every iteration then finds no
eigenvalue in the block and does nothing, so the JS skips the loop when
`M = 0` (same results; no read of an unset entry).
