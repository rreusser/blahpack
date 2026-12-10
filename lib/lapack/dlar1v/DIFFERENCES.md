# dlar1v: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISUPPZ` (output) | 1-based: `ISUPPZ(1)` and `ISUPPZ(2)` are the first and last nonzero rows of `Z` | 0-based: `ISUPPZ[0]` and `ISUPPZ[1]` are the first and last nonzero rows of `Z` |

No entry means "none", so there is no -1 sentinel.

Example: `N = 5`, `b1 = 1`, `bn = 5`, twist `r = 3`, and a `gaptol` large
enough to truncate both sweeps at the twist. Reference: `ISUPPZ = 3 3`.
JS: `ISUPPZ = [2,2]`. With no truncation, reference `ISUPPZ = b1 bn = 1 5`,
JS `ISUPPZ = [0,4]`.

The scalar index arguments `b1`, `bn` and the in/out twist index `r` stay
1-based, as in the reference (ticket 0097), so `ISUPPZ[0] >= b1 - 1` and
`ISUPPZ[1] <= bn - 1`. `dlar1v` returns no `INFO`.
