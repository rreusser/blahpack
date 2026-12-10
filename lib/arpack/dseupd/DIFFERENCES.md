# dseupd: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IPNTR` holds pointers into `WORKD` and `WORKL`. The reference's are 1-based; the JS's are 0-based element offsets, so a caller indexes `workd[ ipntr[0] ]` / `workl[ ipntr[5] ]` directly (with nonzero offsets or strides: `workd[ offsetWorkd + ipntr[0]*strideWorkd ]`).

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IPNTR` entries 4, 5, 6, 10 (input, from `dsaupd`) | 1-based pointers into `WORKL`: H, Ritz values, Ritz estimates, work area | 0-based element offsets into `workl`, as `dsaupd` returns them |
| `IPNTR` entries 3, 7, 8, 9 (output) | 1-based pointers into `WORKL`: next free slot, Ritz values of the original system, their estimates, eigenvector matrix of H | 0-based element offsets into `workl` |

Example (ncv = 6): input reference `IPNTR(5:7) = 1 13 19`, `IPNTR(11) = 61`; JS `ipntr[4..6] = [0, 12, 18]`, `ipntr[10] = 60`. Output reference `IPNTR(4) = 85`, `IPNTR(8:10) = 25 31 37`; JS `ipntr[3] = 84`, `ipntr[7..9] = [24, 30, 36]`.

`base.js` adds 1 to each input pointer and keeps the reference's 1-based `workl` arithmetic, then stores each output pointer minus 1.

- **No -1 sentinel.** No IPNTR entry uses 0 for "none".
- `INFO` keeps the reference's meaning; `IPARAM` holds settings and counts, not positions, and is unchanged.
