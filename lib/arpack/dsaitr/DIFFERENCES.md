# dsaitr: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IPNTR` holds pointers into `WORKD` and `WORKL`. The reference's are 1-based; the JS's are 0-based element offsets, so a caller indexes `workd[ ipntr[0] ]` / `workl[ ipntr[5] ]` directly (with nonzero offsets or strides: `workd[ offsetWorkd + ipntr[0]*strideWorkd ]`).

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IPNTR` (output, entries 0-2) | 1-based starts of X, Y and B*X in `WORKD` (e.g. `2N+1`, `N+1`, `1` for `OP*v_j`) | 0-based element offsets into `workd` (`2N`, `N`, `0`) |

Example (N = 10, the `OP*v_j` request): reference `IPNTR(1:3) = 21 11 1`; JS `ipntr[0..2] = [20, 10, 0]`.

`base.js` keeps its workd pointers (`ipj`, `irj`, `ivj`) 0-based internally and writes them as they are.

- **No -1 sentinel.** No IPNTR entry uses 0 for "none".
- `INFO` keeps the reference's meaning.
- The scalar `k` (the current factorization size) is a count and is unchanged.
