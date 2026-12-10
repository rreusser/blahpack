# dsaupd: Translation Learnings

dsaupd is the top-level reverse-communication driver for the symmetric
eigenproblem. It is a thin wrapper: argument checking, `workl` partitioning,
`ipntr` setup, then a straight pass-through to `dsaup2` on every call.

## ipntr is 0-based throughout (CONVENTIONS S12, ticket 0098)

Every `ipntr` entry is a 0-based element offset into its array:

-   `ipntr[0..2]` into `workd`, written by `dsaup2`/`dsaitr`/`dgetv0`; the
    caller applies OP/B at `workd[ ipntr[0] ]` / `workd[ ipntr[1] ]`.
-   `ipntr[3..6]` and `ipntr[10]` into `workl`, written here and read by
    `dseupd`. The partitioning arithmetic keeps ARPACK's 1-based `ih=1`,
    `ritz=1+2*ncv`, ... (they also feed the `dsaup2` slice offsets as
    `ptr-1`), and the values are stored minus 1.

Until ticket 0098 the workl pointers were 1-based (the mixed convention);
`dseupd` and every caller now read them as 0-based offsets.

## Passing workl slices to dsaup2

`dsaup2` takes `H`, `ritz`, `bounds`, `Q`, and its shift workspace as separate
strided arrays. Here they are all slices of the SAME `workl` buffer, passed as
`workl` with different offsets (`offsetWorkl + (ptr-1)*strideWorkl`, `ptr` the 1-based pointer). `H` and
`Q` are column-major with leading dimension `ldh = ldq = ncv`, so their column
stride passed to `dsaup2` is `ncv*strideWorkl` (two strides, not a scalar
`lda`).

## The info parameter

Like `dsaup2`, the Fortran `info` is intent(inout): read once as the
initial-residual flag (`info != 0` means the caller supplied `resid`) and then
overwritten with the exit status. The JS API takes a trailing `infoIn` (the
input flag) and RETURNS the status. `dsaupd` forwards `infoIn` to `dsaup2` on
every call; `dsaup2` only consults it on its first entry.

## Statistics counters

`iparam(9:11)` (NUMOP / NUMOPB / NUMREO) come from the ARPACK stat COMMON block,
which is stubbed out in this translation. They are set to 0 on exit rather than
tracked.

## Fixtures

Driven with OP=A (standard, B=I), mode 1, `ishift=1`, `info=1` (deterministic
residual). Cases LM/SA/LA match the Fortran to ~1.5e-12 with EXACT
nconv/mxiter/info/ido, confirming the wrapper hands off to `dsaup2` correctly.
The LM Ritz values are bit-consistent with the standalone `dsaup2` LM fixture,
which cross-checks the workl partitioning.
