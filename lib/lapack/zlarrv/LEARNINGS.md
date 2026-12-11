# zlarrv: Translation Learnings

## Translation pitfalls

- The body is DLARRV's with complex `Z`: the representations stored in `Z`
  (`d` in one column, `l` and the shift in the next) are real parts only,
  with the imaginary part set to 0. Retrieval reads the real parts.
- DLARRF cannot write the new representation into complex `Z`, so ZLARRV
  passes WORK regions (INDIN1 = 3N+1, INDIN2 = 4N+1) and copies them; the
  callee scratch therefore starts at 5N+1, not 3N+1 as in DLARRV.
- Index arrays are 0-based at the API (S12), but the body keeps the
  reference's 1-based scalars (IBEGIN, WBEGIN, WINDEX, ISUPMN, ...): convert
  at every read (`ISPLIT[k] + 1`, `IBLOCK[i] + 1 === JBLK`,
  `INDEXW[i] + 1`) and every write (`ISUPPZ = IBEGIN - 1`). ZLAR1V already
  returns a 0-based support, so the support bookkeeping adds 1 after the call
  and the block offset `OLDIEN` before the 1-based zeroing loops.
- ZLAR1V's twist index `r` is an in/out scalar: copy `IWORK(IINDR+WINDEX)`
  into a length-1 Int32Array before each call and back after it.
- DLARRE leaves NSPLIT and ISPLIT unset when N = 1 (ZSTEMR never calls
  ZLARRV there); the Fortran test sets them.

## Dependency interface surprises

- DLARRB is called with RTOL1 = 0 for a singleton; it then reads its gap
  only through `maxnum( RTOL1*GAP, ... )`, so the gap passed does not matter.
- DLARRB never returns nonzero, so the -1 and -3 returns are unreachable; the
  `return 5` after MAXITR is unreachable because bisection is forced first.
- DLARRF can fail (return -2): reached by the matrix `x_dlarrf_fails` (glued
  Wilkinson blocks, from the DLARRV test).

## Complex number handling

- The only complex arithmetic is inside ZLAR1V (real-by-complex products,
  ticket 0152) and ZDSCAL. The imaginary parts of the eigenvectors are zeros
  whose sign comes from those products; default-mode tests compare them by
  value, the reference-exact mode (`--import ./bin/exact-mode.mjs`) bit for
  bit, and both pass.

## Coverage gaps

- Lines that stay uncovered: the NDEPTH > M guard, the `J = dou` retrieval
  (unreachable, see the comment), the DLARRB error returns and `return 5`.
- Value mutants that survive (no killing input found): `NDEPTH > M` -> `>=`;
  `WBEGIN + OLDLST - 1 < WEND` -> `<=` (it changes WGAP(WEND), which the
  singleton step overwrites unless a child cluster at the block's end feeds
  it to DLARRF where it binds); the copy loop of a new representation to
  `IN` (differs only when DLARRF then fails); the floating-point equality
  boundaries of the Rayleigh quotient tests (`RESID > TOL*GAP`,
  `|RQCORR| > RQTOL*|LAMBDA|`, `RIGHT - LEFT < RQTOL*|LAMBDA|`); and the
  deletions of `USEDBS = true` and `STP2II = false`. DLARRV has the same
  survivors.

## Testing

- The fixture repeats every matrix of test_dlarrv.f90 (cases `x_*`, with its
  edits of DLARRE's output) and adds perturbed cases found by searching
  thousands of random matrices for inputs that take rare branches (support
  shrinking during the Rayleigh quotient iteration, restarted bisection,
  representation trees two levels deep at the end of a block).
- The layout test also checks that nothing is written outside the N-by-M
  part of Z or past the 12N / 7N workspaces.
