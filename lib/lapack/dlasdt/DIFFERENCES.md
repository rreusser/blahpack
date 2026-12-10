# dlasdt: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `INODE` (output) | 1-based row of the center of each subproblem | 0-based |

`NDIML` and `NDIMR` hold the sizes of the left and right children, not
positions: unchanged. No entry uses 0 to mean "none", so there is no -1
sentinel.

Example: `N = 7`, `msub = 2` (`lvl = 2`, `nd = 3`).
Reference: `INODE = 4 2 6`, `NDIML = 3 1 1`, `NDIMR = 3 1 1`.
JS: `INODE = [3,1,5]`, `NDIML = [3,1,1]`, `NDIMR = [3,1,1]`.

- `base.js` stores the root as `N/2` (the reference: `N/2 + 1`); the
  children are computed from their parent by the reference's own
  recurrences, which are the same in either base. Node numbers (the slots of
  the three arrays) count from 0.
- The scalar outputs `lvl` and `nd` are counts, unchanged.
