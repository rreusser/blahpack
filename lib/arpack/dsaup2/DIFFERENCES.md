# dsaup2: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IPNTR` holds pointers into `WORKD` and `WORKL`. The reference's are 1-based; the JS's are 0-based element offsets, so a caller indexes `workd[ ipntr[0] ]` / `workl[ ipntr[5] ]` directly (with nonzero offsets or strides: `workd[ offsetWorkd + ipntr[0]*strideWorkd ]`).

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IPNTR` (output, entries 0-2) | 1-based starts of X, Y (and B*X) in `WORKD`, set here or by `dgetv0`/`dsaitr` | 0-based element offsets into `workd` |

Example (N = 10, the B*resid request before the shift step): reference `IPNTR(1:2) = 11 1`; JS `ipntr[0..1] = [10, 0]`.

- **No -1 sentinel.** No IPNTR entry uses 0 for "none".
- `INFO` keeps the reference's meaning.
