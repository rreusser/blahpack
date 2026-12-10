# dlagts: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IN` (input, length `N`) is `dlagtf`'s output, whose last entry changed base:

| Entry | Reference (Fortran) | JS |
|---|---|---|
| `IN(1..N-1)` / `IN[0..N-2]` | interchange flags (`1` if rows `k` and `k+1` were interchanged, else `0`) | unchanged flags |
| `IN(N)` / `IN[N-1]` | 1-based index of the first small diagonal element of `U`, `0` if none | 0-based index, **-1** if none |

`dlagts` reads only the flags (`IN(K-1)` for `K = 2..N` in the reference,
`IN[k-1]` for `k = 1..N-1` here) and never reads `IN[N-1]`, so its results do
not depend on the change: passing `dlagtf`'s 0-based `IN` gives the same
solution as the reference given its 1-based one.

Example: `N = 5` with reference `IN = 1 0 1 1 5`; the JS caller passes
`[1,0,1,1,4]`, and `dlagts` reads `1 0 1 1` in both.

- `INFO` keeps the reference's meaning.
- No scalar index argument is involved.
