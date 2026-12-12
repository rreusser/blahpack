# dlar1v: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISUPPZ` (output) | 1-based: `ISUPPZ(1)` and `ISUPPZ(2)` are the first and last nonzero rows of `Z` | 0-based: `ISUPPZ[0]` and `ISUPPZ[1]` are the first and last nonzero rows of `Z` |

No entry means "none", so there is no -1 sentinel.

The scalar indices are 0-based too:

| Scalar | Reference (Fortran) | JS |
|---|---|---|
| `b1`, `bn` (input) | 1-based first and last rows of the submatrix | 0-based |
| `r` (in/out) | 1-based twist index; `R = 0` on input selects it | 0-based twist index; `r = -1` on input selects it |

Example: `N = 5`, rows 1 to 5 (JS `b1 = 0`, `bn = 4`), twist `R = 3`
(JS `r = 2`), and a `gaptol` large enough to truncate both sweeps at the
twist. Reference: `ISUPPZ = 3 3`, `R = 3`. JS: `ISUPPZ = [2,2]`, `r = 2`.
With no truncation, reference `ISUPPZ = B1 BN = 1 5`, JS
`ISUPPZ = [b1,bn] = [0,4]`. `dlar1v` returns no `INFO`.
