# dgetv0: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IPNTR` holds pointers into `WORKD` and `WORKL`. The reference's are 1-based; the JS's are 0-based element offsets, so a caller indexes `workd[ ipntr[0] ]` / `workl[ ipntr[5] ]` directly (with nonzero offsets or strides: `workd[ offsetWorkd + ipntr[0]*strideWorkd ]`).

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IPNTR` (output, entries 0-1) | 1-based: `IPNTR(1)`, `IPNTR(2)` are the start of X and Y in `WORKD` (`1`, `N+1` or `N+1`, `1`) | 0-based element offsets into `workd` (`0`, `N` or `N`, `0`) |

Example (N = 10, first operator request): reference `IPNTR(1:2) = 1 11`; JS `ipntr[0..1] = [0, 10]`, so the caller reads X at `workd[ ipntr[0] ]` and writes Y at `workd[ ipntr[1] ]`.

`base.js` writes the 0-based values directly (`ipntr[0] = 0; ipntr[1] = N`, ...); offsets count elements of `workd` relative to `offsetWorkd` in units of `strideWorkd`.

- **No -1 sentinel.** No IPNTR entry uses 0 for "none".
- `ierr` keeps the reference's meaning (this routine returns `ipntr`, not INFO).
- The scalar `j` (the column of `V` the new vector extends) is 0-based: the reference's `J` is the JS's `j + 1`. `j = 0` generates the first vector (reference `J = 1`); `j > 0` is a restart, orthogonalized against columns `0..j-1` of `V` (reference: the first `J-1` columns).
