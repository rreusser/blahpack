# dlasd2: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

The index arrays hold 0-based positions; the reference's hold 1-based ones.
None uses 0 to mean "none", so there is no -1 sentinel.

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IDXQ` (in/out) | 1-based permutation sorting each block (`IDXQ(1:NL)` the upper, `IDXQ(NL+2:N)` the lower, each counting from 1 within its block); overwritten with the merged positions | 0-based, same layout, each counting from 0 within its block |
| `IDX` (output, entries 2..N) | 1-based permutation from `DLAMRG` sorting `DSIGMA(2:N)`, counted from `DSIGMA(2)` | 0-based, counted from `DSIGMA[1]` |
| `IDXC` (output, entries 2..N) | 1-based position in `IDXP` of each column, grouped by type | 0-based |
| `IDXP` (output, entries 2..N) | 1-based row of `d`: non-deflated first, deflated last | 0-based |

The first entry of `IDX`, `IDXC` and `IDXP` is not referenced, in either.
`COLTYP` holds column types (1 to 4) and, on exit, their counts, not
positions: unchanged.

Example: `NL = NR = 2`, `SQRE = 0`, `d = 1 3 0 2 4`, `alpha = 0.5`,
`beta = 0.7` (K = 2: three values deflate; entries 2..5 shown for `IDX`, `IDXC`, `IDXP`).
Reference: `IDXQ = 1 2 . 1 2` in, `1 2 3 4 5` out; `IDX = 1 3 2 4`;
`IDXC = 2 3 4 5`; `IDXP = 3 5 4 2`.
JS: `IDXQ = [0,1,.,0,1]` in, `[0,1,2,3,4]` out; `IDX = [0,2,1,3]`;
`IDXC = [1,2,3,4]`; `IDXP = [2,4,3,1]`.

- `base.js` keeps the reference's 1-based loop counters and positions
  (`j`, `jprev`, `jp`, `idxj`, `idxjp`) and converts each index-array value
  as it reads (+1) or writes (-1) it. Every floating-point result is
  unchanged.
- The return value (`INFO`) keeps the reference's meaning. The scalars `nl`,
  `nr` and `sqre` are sizes, not indices.
