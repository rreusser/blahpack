# dzasum: Differences from the Reference Implementation

## [CONTRACT] base.js — negative and zero strides are walked, as in stdlib

The reference (BLAS 3.12.1 `dzasum.f`) returns 0 when `INCX <= 0`. Our
`base.js` instead walks the stride from `offsetX`, as
`@stdlib/blas/base/dzasum` does: a negative stride visits the logical vector
whose first element is at `offsetX`, and a zero stride sums the element at `offsetX` N times.
`N < 1` is unchanged.

- **Why**: CONVENTIONS S13 requires `base.js` to honor any layout the caller
  describes, negative strides included. With the reference guard, the column
  norms (`CNORM`) of `zlatrs`, `zlatps` and `zlatbs` all came out 0 for a
  negative matrix stride, and the scaled solve went wrong (ticket 0044).
- **Effect on positive strides**: none. Every call with `strideX > 0` gives the
  same result as before, which covers all of LAPACK's own calls to DZASUM that
  the tests reach.
