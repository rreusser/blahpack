# zlarf1l: Differences from the reference

## Negative `strideV`

The reference's `INCV < 0` path does not address V consistently:
the FIRSTV scan starts at `V(1)` and steps by `INCV`, which for `INCV < 0`
walks below V's first element (and V(1) is then the logical last element, the
implicit unit one). No caller in LAPACK 3.12.1 passes `INCV < 0`.

Here `offsetV` addresses logical element 1 whatever the stride's sign (the
stdlib convention), logical element `k` is at `offsetV + (k-1)*strideV`, and
the scan starts at `offsetV`. A negative stride gives exactly the result of
the same logical vector stored with a positive stride (tested).

## Quick return for `M = 0` or `N = 0`

`base.js` returns `C` unchanged when `M` or `N` is zero, as `strided.js`
already did before its `WORK` check. The reference has no such test: with
`SIDE = 'L'` and `M = 0` it sets `LASTV = 0`, calls `ILAZLC( 0, N, C, LDC )`,
which reads `C(0,N)`, and can then update the first row of `C` (likewise the
first column for `SIDE = 'R'`, `N = 0`). `dlarf1f` has the same guard.
Found by `bin/wrapper-replay.mjs` (zero-size `M = 0`: `strided.js` and
`base.js` disagreed).
