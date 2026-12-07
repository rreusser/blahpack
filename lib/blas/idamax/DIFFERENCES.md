# idamax: Differences from the Reference Implementation

## [CONTRACT] base.js — negative and zero strides are walked, as in stdlib

The reference (BLAS 3.12.1 `idamax.f`) returns no index (-1 in the 0-based port) when `INCX <= 0`. Our
`base.js` instead walks the stride from `offsetX`, as
`@stdlib/blas/base/idamax` does: a negative stride visits the logical vector
whose first element is at `offsetX`, and a zero stride returns 0, the first of N equal entries.
`N < 1` is unchanged.

- **Why**: CONVENTIONS S13 requires `base.js` to honor any layout the caller
  describes, negative strides included. With the reference guard, the pivot
  search of `dgetrf`, `dgbtrf`, `dsytrf` and the rest of their families found no
  pivot for a negative row stride and returned NaN with `info = 0` (ticket 0017); `dlaqtr`
  read the wrong element as its maximum (ticket 0044).
- **Effect on positive strides**: none. Every call with `strideX > 0` gives the
  same result as before, which covers all of LAPACK's own calls to IDAMAX that
  the tests reach.
