# zggsvd3: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IWORK` (out, length `N`) holds the sorting information of the generalized
singular values, 0-based. The reference sets, for `I = 1, ..., MIN(L, M-K)`,
`IWORK(K+I) = K + ISUB` (1-based position of the I-th largest `ALPHA`) and
documents: for `I = K+1, ..., MIN(M, K+L)`, swap `ALPHA(I)` and
`ALPHA(IWORK(I))`. The JS stores the same positions 0-based: for
`i = K, ..., min(M, K+L)-1`, swap `ALPHA[i]` and `ALPHA[IWORK[i]]`.

- **Example** (the `basic_3x3_2x3` test: `M = N = 3`, `P = 2`, `K = 1`, `L = 2`,
  already sorted): reference `IWORK(2:3) = 2 3`; JS `IWORK[1..2] = [1, 2]`.
- Entries of `IWORK` before position `K` are left over from the workspace use
  in `zggsvp3` and are not part of the interface (in either version).
- `INFO` keeps the reference's meaning. The outputs `K` and `L` are counts, not
  indices, and are unchanged.
