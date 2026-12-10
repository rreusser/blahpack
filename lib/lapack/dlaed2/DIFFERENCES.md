# dlaed2: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

The index arrays hold 0-based positions; the reference's hold 1-based ones.
None uses 0 to mean "none", so there is no -1 sentinel.

| Array | Reference (Fortran) | JS |
|---|---|---|
| `INDXQ` (in/out) | 1-based permutation sorting each sub-problem (positions within the half); on exit the second half is shifted by `N1` | 0-based, same meaning and the same shift by `N1` |
| `INDX` (output) | 1-based column of `Q` for each sorted position | 0-based |
| `INDXC` (output) | 1-based position in `INDXP` of each column, grouped by type | 0-based |
| `INDXP` (output) | 1-based column of `Q`: non-deflated first, deflated last | 0-based |

`COLTYP` holds column types (1 to 4) and, on exit, their counts, not positions:
unchanged.

Example: `N = 6`, `N1 = 3`, `d = 1 3 5 2 4 6`, no deflation.
Reference: `INDXQ = 1 2 3 1 2 3` in, `1 2 3 4 5 6` out; `INDXC = 1 3 5 2 4 6`;
`INDXP = 1 4 2 5 3 6`.
JS: `INDXQ = [0,1,2,0,1,2]` in, `[0,1,2,3,4,5]` out; `INDXC = [0,2,4,1,3,5]`;
`INDXP = [0,3,1,4,2,5]`.

- `base.js` indexes 0-based throughout; `dlamrg`'s output is already 0-based
  and indexes `INDXQ` directly. Every floating-point result is unchanged.
- The return value (`INFO`) keeps the reference's meaning. The scalar `n1` (the
  size of the first sub-problem) is a count, not an index.
