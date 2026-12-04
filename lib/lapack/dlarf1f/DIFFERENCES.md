# dlarf1f: differences from the reference

## A negative `strideV` addresses the logical reflector

`base.js` reads logical element `k` of `v` (1-based) at
`offsetV + (k-1)*strideV`, for either sign of the stride, and skips logical
element 1, the implicit unit.

The reference skips the first element by passing `V(1+INCV)` to `DGEMV` and
`DGER`. With `INCV > 0` that is logical element 2. With `INCV < 0`,
BLAS addressing puts logical element 1 at the highest address, so
`V(1+INCV)` lies before the start of `V`: the reference reads outside the
vector (and the `LASTV` scan starts at `V(1)`, the logical last element).
No caller in reference LAPACK passes a negative `INCV`.

For `INCV > 0` the two are identical. Test: `test/test.strided.js`,
"negative strideV addresses the same logical reflector", which reproduces
every Fortran fixture case with `strideV = -1` and `-2`.

## Quick return for `M = 0` or `N = 0`

`base.js` (and `strided.js`, before the `WORK` check) returns `C` unchanged
when `M` or `N` is zero. The reference has no such test. With `SIDE = 'L'`,
`M = 0` it sets `LASTV = 0`, calls `ILADLC( 0, N, C, LDC )`, which reads
`C(0,N)`, and, if that is non-zero, skips the `LASTV = 1` branch and runs
`DAXPY` on the first row of `C` (likewise the first column for `SIDE = 'R'`,
`N = 0`). `dlarf1l` needs no guard: its `LASTV > 0` tests cover this.
