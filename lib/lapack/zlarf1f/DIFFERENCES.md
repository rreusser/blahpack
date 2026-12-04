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
