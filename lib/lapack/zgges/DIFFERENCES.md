# zgges: Differences from the Reference Implementation

## [REFERENCE] Eigenvalues passed to `selctg` when A was scaled

When the norm of `A` is outside `[SMLNUM, BIGNUM]`, ZGGES scales `A` to
`ANRMTO` before the QZ step. Before calling `SELCTG`, the reference
(`zgges.f` lines 528-533, "Undo scaling on eigenvalues before selecting")
calls `ZLASCL( 'G', 0, 0, ANRM, ANRMTO, N, 1, ALPHA, N, IERR )`, which
applies the scaling a second time instead of undoing it (likewise `BNRM` and
`BETA`). `SELCTG` then sees the eigenvalues times `(ANRMTO/ANRM)**2`, so a
selection by magnitude picks the wrong ones, and the final recount on the
unscaled values can report `INFO = N+2`.

`base.js` scales from `ANRMTO` to `ANRM`, as DGGES, DGGES3, ZGGESX and DGGESX
do; CGGES, CGGES3 and ZGGES3 share the reference's slip. With unscaled `A`
and `B` (the usual case) nothing differs.

- **Oracle**: ZGGESX, the same algorithm with the scaling undone. The Fortran
  cases `sort_scaled_zgges` and `sort_scaled_zggesx`
  (`test/fortran/test_zgges.f90`) run both on `A = diag(3e-160, 1e-160)` with
  a selection of `|lambda| < 2e-160`; the JS matches ZGGESX bit for bit
  (`SELCTG`'s inputs, `INFO = 0`, `SDIM = 1`, `ALPHA`), where ZGGES passes
  `SELCTG` about `1.5e-117` and `5e-118` and returns `INFO = N+2`.
- Ticket 0084.
