# dsaupd: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IPNTR` holds pointers into `WORKD` and `WORKL`. The reference's are 1-based; the JS's are 0-based element offsets, so a caller indexes `workd[ ipntr[0] ]` / `workl[ ipntr[5] ]` directly (with nonzero offsets or strides: `workd[ offsetWorkd + ipntr[0]*strideWorkd ]`).

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IPNTR` entries 0-2 (output) | 1-based starts of X, Y, B*X in `WORKD` | 0-based element offsets into `workd` |
| `IPNTR` entries 3-6, 10 (output) | 1-based pointers into `WORKL`: next free slot, H, Ritz values, Ritz estimates, shift workspace | 0-based element offsets into `workl` |

Example (N = 10, ncv = 6, after convergence): reference `IPNTR = 21 11 1 79 1 13 19 . . . 61`; JS `ipntr = [20, 10, 0, 78, 0, 12, 18, ., ., ., 60]`. The Ritz values start at `workl[ ipntr[5] ]` (reference `WORKL(IPNTR(6))`).

`base.js` keeps the reference's 1-based partitioning arithmetic (`ih = 1`, `ritz = ih + 2*ncv`, ...) and stores each workl pointer minus 1. Before ticket 0098 the workl entries were 1-based while the workd entries were 0-based.

- **No -1 sentinel.** No IPNTR entry uses 0 for "none".
- `INFO` keeps the reference's meaning; `IPARAM` holds settings and counts, not positions, and is unchanged.
- `ipntr[7..9]` are left untouched, as in the reference (`dseupd` sets them).
