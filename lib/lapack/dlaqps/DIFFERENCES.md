# dlaqps: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`JPVT` (in/out) is a 0-based column permutation: `JPVT[i] = k` means column
`k` of the full matrix `A` is in position `i` of `A*P`. The reference stores the
same permutation 1-based. dlaqps only swaps entries of `JPVT` (it never creates a
value), so it returns 0-based values when given 0-based values; it has no
"free/fixed" flag (that is `dgeqp3`'s entry convention, where -1 marks a free
column).

- **Example** (the 4x3 `basic_4x3` test of dlaqp2, columns factored in place):
  reference entry `JPVT = 1 2 3`, exit `2 3 1`; JS entry `[0, 1, 2]`, exit
  `[1, 2, 0]`.
- There is no `INFO` (the reference has none). The scalar `offset` (rows already factored) is a count
  and is unchanged.
