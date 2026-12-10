# dlarra: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISPLIT` (output) | 1-based: `ISPLIT(k)` is the last row of block `k`; `ISPLIT(NSPLIT) = N` | 0-based: `ISPLIT[k]` is the last row of block `k` (blocks count from 0); `ISPLIT[nsplit-1] = N-1` |

No entry means "none", so there is no -1 sentinel.

Example: a 4x4 `T` whose first and third off-diagonals are negligible
(`spltol < 0`). Reference: `NSPLIT = 3`, `ISPLIT = 1 3 4`.
JS: `nsplit = 3`, `ISPLIT = [0,2,3]`. An unsplit 4x4 `T`: reference
`ISPLIT = 4`, JS `ISPLIT = [3]`.

`INFO` keeps the reference's meaning. `dlarra` has no scalar index arguments.
