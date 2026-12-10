# dgeqp3: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`JPVT` (in/out, length `N`) is 0-based in both directions, and the
reference's "free column" value 0 becomes -1.

- **On entry**: the reference treats `JPVT(J) .NE. 0` as "column J is fixed"
  (moved to the front of `A*P`) and `JPVT(J) = 0` as "column J is free". The JS
  treats `JPVT[j] = -1` as free and **any other value, 0 included, as fixed**.
  A zero-filled `Int32Array` (the natural default) therefore fixes every column
  and no pivoting happens: fill it with -1 (`new Int32Array( N ).fill( -1 )`)
  for ordinary column-pivoted QR.
- **On exit**: the reference stores `JPVT(J) = K`, 1-based: column J of `A*P`
  was column K of `A`. The JS stores the same column, 0-based.
- **Example** (the 4x3 matrix of the `fixed_two_cols` test, columns 1 and 3
  fixed): reference entry `JPVT = 1 0 1`, exit `JPVT = 1 3 2`; JS entry
  `JPVT = [0, -1, 0]`, exit `JPVT = [0, 2, 1]`. With every column free: reference
  entry `0 0 0`, JS entry `[-1, -1, -1]`; for the 4x3 `rect_4x3` matrix the
  reference returns `2 3 1` and the JS `[1, 2, 0]`.
- `INFO` keeps the reference's meaning. dgeqp3 has no scalar index arguments.
- `dlaqp2` and `dlaqps`, which dgeqp3 calls, update `JPVT` by swapping entries only,
  so they carry the 0-based values through unchanged.
