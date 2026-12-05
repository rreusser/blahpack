# dlarf1l: differences from the reference

## `SIDE = 'R'` with `v(1:N-1) = 0` scales column `N`, not column 1

When every explicit element of `v` is zero, `H = I - tau*e(N)*e(N)**T`, so
`C*H` scales column `LASTV = N` of `C` by `1 - tau`. For `SIDE = 'R'` the
reference instead does

```fortran
CALL DSCAL(LASTC, ONE - TAU, C, 1)
```

which scales column 1. The `SIDE = 'L'` branch, and `SLARF1L`, `CLARF1L` and
`ZLARF1L` of the same release, use the right column (`C( 1, LASTV )`), so
this is a typo in `DLARF1L` 3.12.1. It shows whenever `N > 1` (checked by
compiling the 3.12.1 source: a 3-by-4 `C`, `v = 0`, `tau = 1.7` scaled
column 1).

`base.js` scales `C(1:lastc, lastv)`. For `N = 1` the two agree (the
fixture case `right_n1`). Test: `test/test.strided.js`, "right side with
v(1:N-1) = 0 scales column N", which also checks the result against
`dlarf` with an explicit `v = e(N)`.

## A negative `strideV` addresses the logical reflector

`base.js` reads logical element `k` of `v` (1-based) at
`offsetV + (k-1)*strideV`, for either sign of the stride; logical element
`lastv` (the implicit unit) is never read.

The reference starts the leading-zero scan at `V(1)` and steps by `INCV`.
With `INCV < 0`, BLAS addressing puts logical element 1 at the highest
address, so `V(1)` is the implicit unit element and the scan walks off the
start of `V`. No caller in reference LAPACK passes a negative `INCV`.

For `INCV > 0` the two are identical. Test: `test/test.strided.js`,
"negative strideV addresses the same logical reflector", which reproduces
every Fortran fixture case with `strideV = -1` and `-2`.

## Quick return for `M = 0` or `N = 0`

`strided.js` returns `C` unchanged when `M` or `N` is zero, before the
`WORK` check (as `dlarf` does). The reference has no such test; with
`SIDE = 'L'`, `M = 0` it calls `ILADLC( 0, N, C, LDC )`, which reads `C(0,N)`.
