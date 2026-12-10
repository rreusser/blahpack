# dlagtf: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IN` (output, length `N`) mixes flags and one position:

| Entry | Reference (Fortran) | JS |
|---|---|---|
| `IN(1..N-1)` / `IN[0..N-2]` | `IN(k) = 1` if rows `k` and `k+1` were interchanged at step `k`, else `0` | unchanged: `IN[k] = 1` if rows `k` and `k+1` (0-based) were interchanged, else `0` (flags, not positions) |
| `IN(N)` / `IN[N-1]` | the 1-based index `j` of the first diagonal element of `U` with `abs(u(j,j)) <= norm((T - lambda*I)(j)) * TOL`; `0` if there is none | the 0-based index of that element; **-1** if there is none |

For `N = 1`, the single entry is the position: the reference sets `IN(1) = 1`
when `A(1) - lambda = 0`, else `0`; the JS sets `IN[0] = 0`, else `-1`.

Example: `N = 5`, `a = 2`, `b = c = 1` (all entries), `lambda = 2`.
Reference: `IN = 1 0 1 1 5`. JS: `IN = [1,0,1,1,4]`. With `N = 1`,
`a = [5]`, `lambda = 3`: reference `IN = 0`, JS `IN = [-1]`.

- `INFO` keeps the reference's meaning.
- No scalar index argument is involved.
- `dlagts` takes this `IN` and reads only the flags `IN[0..N-2]`.
