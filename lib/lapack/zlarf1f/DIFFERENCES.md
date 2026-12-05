# zlarf1f: Differences from the reference

## Negative `strideV`

The reference's `INCV < 0` path does not address V consistently:
it scans for LASTV from `V(1)` (correct under the BLAS start-index rule) but
then passes `V(1+INCV)`, an element below V's first, to ZGEMV and ZGERC. No
caller in LAPACK 3.12.1 passes `INCV < 0`.

Here `offsetV` addresses logical element 1 whatever the stride's sign (the
stdlib convention), logical element `k` is at `offsetV + (k-1)*strideV`, and
every step uses that: the scan starts at element `lastv`, and ZGEMV/ZGERC get
element 2 (`offsetV + strideV`). A negative stride gives exactly the result of
the same logical vector stored with a positive stride (tested).

## Quick return for `M = 0` or `N = 0`

`base.js` returns `C` unchanged when `M` or `N` is zero, as `strided.js`
already did before its `WORK` check. The reference has no such test: with
`SIDE = 'L'` and `M = 0` it sets `LASTV = 0`, calls `ILAZLC( 0, N, C, LDC )`,
which reads `C(0,N)`, and can then update the first row of `C` (likewise the
first column for `SIDE = 'R'`, `N = 0`). `dlarf1f` has the same guard.
Found by `bin/wrapper-replay.mjs` (zero-size `M = 0`: `strided.js` and
`base.js` disagreed).
