# zhsein: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

| Array | Reference (Fortran) | JS |
|---|---|---|
| `IFAILL` (output) | `IFAILL(i) = K`, the 1-based index of the eigenvalue `W(K)` whose left eigenvector (column `i` of `VL`) failed to converge; `0` if it converged | `IFAILL[i] = k`, the 0-based index of that eigenvalue `w[k]`; **-1** if it converged |
| `IFAILR` (output) | the same for the right eigenvector in column `i` of `VR` | the same, 0-based, **-1** if it converged |

Only the first `M` entries are written (one per column of `VL`/`VR` used);
entries `M..mm-1` keep what the caller put there. `IFAILL` is not referenced
when `side = 'right'`, nor `IFAILR` when `side = 'left'`.

Example: a 3x3 `H`, `side = 'right'`, every eigenvector failing to converge.
Reference: `IFAILR = 1 2 3`. JS: `IFAILR = [0,1,2]`. Two selected eigenvalues
of a 5x5 `H` that both converge: reference `IFAILR = 0 0`, JS `[-1,-1]`.

- `INFO` keeps the reference's meaning (the number of eigenvectors that failed
  to converge, or a negative argument error code).
- No scalar index argument is involved.
