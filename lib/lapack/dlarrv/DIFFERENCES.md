# dlarrv: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISPLIT` (input) | 1-based: block `k` ends at row `ISPLIT(k)` | 0-based: block `k` ends at row `ISPLIT[k]` |
| `IBLOCK` (input) | 1-based block numbers: `IBLOCK(i) = 1` for the first block | 0-based: `IBLOCK[i] = 0` for the first block |
| `INDEXW` (input) | 1-based index of each eigenvalue within its block | 0-based index within its block |
| `ISUPPZ` (output) | 1-based: eigenvector `i` is nonzero in rows `ISUPPZ(2i-1)` to `ISUPPZ(2i)` | 0-based: eigenvector `i` (0-based) is nonzero in rows `ISUPPZ[2i]` to `ISUPPZ[2i+1]` |

No entry means "none", so there is no -1 sentinel. `ISUPPZ` entries of
eigenvectors outside `dol:dou` are not written (as in the reference).

Example: the 2-by-2 matrix `[ 2, 0.75; 0.75, -1 ]` as one block. Reference:
`ISPLIT = 2`, `IBLOCK = 1 1`, `INDEXW = 1 2`, output `ISUPPZ = 1 2 1 2`.
JS: `ISPLIT = [1]`, `IBLOCK = [0,0]`, `INDEXW = [0,1]`, output
`ISUPPZ = [0,1,0,1]`.

The scalar indices `dol` and `dou` are 0-based too: the reference's
`DOL = 1`, `DOU = M` (all eigenvectors) is `dol = 0`, `dou = M-1`. The
twist indices kept in `IWORK(1:N)` (workspace) stay 1-based, as in the
reference, and are converted at each call of `dlar1v`. `INFO` keeps the
reference's values.
