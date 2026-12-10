# dhsein: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IFAILL` (output) | `IFAILL(i) = K`, the 1-based index of the eigenvalue `WR(K) + i*WI(K)` whose left eigenvector (column `i` of `VL`) failed to converge; `0` if it converged | `IFAILL[i] = k`, the 0-based index of that eigenvalue (`WR[k]`, `WI[k]`); **-1** if it converged |
| `IFAILR` (output) | the same for the right eigenvector in column `i` of `VR` | the same, 0-based, **-1** if it converged |

Both columns of a complex pair get the same value, as in the reference. Only
the first `M` entries are written (one per column of `VL`/`VR` used); entries
`M..mm-1` keep what the caller put there. `IFAILL` is not referenced when
`side = 'right'`, nor `IFAILR` when `side = 'left'`.

Example: a 4x4 `H` with two complex pairs, `side = 'both'`, every eigenvector
failing to converge. Reference: `IFAILL = IFAILR = 1 1 3 3`. JS:
`IFAILL = IFAILR = [0,0,2,2]`. Where every selected eigenvector converges, the
reference's `0 0 0` is `[-1,-1,-1]` in JS.

- `INFO` keeps the reference's meaning (the number of eigenvectors that failed
  to converge, or a negative argument error code).
- No scalar index argument is involved.
