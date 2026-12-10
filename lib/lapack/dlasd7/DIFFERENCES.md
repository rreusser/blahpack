# dlasd7: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

The index arrays hold 0-based positions; the reference's hold 1-based ones.
None uses 0 to mean "none", so there is no -1 sentinel.

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IDXQ` (in/out) | 1-based permutation sorting each block (`IDXQ(1:NL)` the upper, `IDXQ(NL+2:N)` the lower, each counting from 1 within its block); overwritten with the merged positions | 0-based, same layout, each counting from 0 within its block |
| `IDX` (output, entries 2..N) | 1-based permutation from `DLAMRG` sorting `DSIGMA(2:N)`, counted from `DSIGMA(2)` | 0-based, counted from `DSIGMA[1]` |
| `IDXP` (output, entries 2..N) | 1-based row of `d`: non-deflated first, deflated last | 0-based |
| `PERM` (output, entries 2..N) | 1-based permutation applied to each singular block | 0-based |
| `GIVCOL` (output, `givptr`-by-2) | 1-based pair of columns of each Givens rotation | 0-based |

The first entry of `IDX`, `IDXP` and `PERM`, and the rows of `GIVCOL` past
`givptr`, are not referenced, in either.

Example: `NL = NR = 3`, `SQRE = 0`, `d = 1 2 3 0 1 2 4`, `alpha = 0.5`,
`beta = 0.3` (two rotations; entries 2..7 shown for `IDXP` and `PERM`).
Reference: `IDXP = 3 5 6 7 4 2`, `PERM = 5 6 3 7 2 1`,
`GIVCOL(1:2,1) = 5 6`, `GIVCOL(1:2,2) = 1 2`.
JS: `IDXP = [2,4,5,6,3,1]`, `PERM = [4,5,2,6,1,0]`,
`GIVCOL[0:2,0] = [4,5]`, `GIVCOL[0:2,1] = [0,1]`.

- `base.js` keeps the reference's 1-based loop counters and positions
  (`j`, `jprev`, `jp`, `idxj`, `idxjp`) and converts each index-array value
  as it reads (+1) or writes (-1) it. Every floating-point result is
  unchanged.
- The return value (`INFO`) keeps the reference's meaning. The output
  `givptr` is a count (the number of rotations), unchanged; `nl`, `nr` and
  `sqre` are sizes.
