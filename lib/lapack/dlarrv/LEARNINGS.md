# dlarrv: Translation Learnings

## Translation pitfalls

- DLARRE's `N = 1` path sets neither `NSPLIT` nor `ISPLIT`, so a Fortran test
  that feeds DLARRE's outputs to DLARRV at `N = 1` reads an uninitialized
  `ISPLIT(1)` (garbage fixture). DSTEMR never calls DLARRV for `N = 1`; the
  test sets `ISPLIT(1) = 1` itself.
- Internals kept 1-based with base pointers (`bX = offsetX - strideX`): the
  routine mixes W indices, block-relative indices, the IWORK cluster lists and
  WORK partitions (`INDLD`, `INDLLD`, `INDWRK`), all 1-based in the reference.
  Only the index-array reads (`ISPLIT`, `IBLOCK`, `INDEXW`: `+ 1`) and the
  `ISUPPZ` writes (`- 1`) convert.
- DLAR1V's twist index `r` is an `Int32Array(1)` without an offset, but the
  reference passes `IWORK(IINDR+WINDEX)` in place: copy it into a scratch
  array before the call and back after.
- DLAR1V writes a 0-based, block-relative support; adding `OLDIEN` gives the
  0-based global row, as the reference's 1-based arithmetic does. `ISUPMN` /
  `ISUPMX` stay 1-based (`+ 1` when read from `ISUPPZ`).
- `DONE` is computed but never read in the reference; it is dropped.

## Dependency interface surprises

- `dlarrb`, `dlarrf` take `w`/`WGAP`/`WERR` from the block's first eigenvalue
  plus a 1-based `offset`/cluster bounds; pass `offset = INDEXW[wbegin]`
  (the 0-based value equals the reference's `INDEXW(WBEGIN) - 1`).
- `dlarrb` always returns 0, so DLARRV's INFO = -1 and -3 are unreachable.

## Missing automation

- `bin/gen-benchmark.mjs` does not know the `{Layout}` JSDoc type that
  `lint:spec-jsdoc` requires on `order`, so the wrapper benchmark fails to
  generate ("unsupported param types: order:Layout"); it was generated with the
  tag temporarily read as `{string}`.
- Finding inputs for the rare Rayleigh-quotient paths (rejected correction,
  bisection fallback, MAXITR, second step, DLARRF failure) took an
  instrumented copy of dlarrv.f run over thousands of DLARNV matrices; a
  reusable "path finder" harness for Fortran routines would help.

## Coverage gaps

- Unreachable: `ndepth > M` (each level resolves an eigenvalue), the DLARRB
  failure returns (-1, -3), `j = dou` at depth > 0 (clusters starting after
  `dou` are skipped), and `INFO = 5` (after MAXITR the next pass uses
  bisection and exits).
- The zeroing of `Z` outside a support that shrank between iterations
  (`isupmn < zfrom`, `isupmx > zto`) is reached only by poor eigenvalue
  approximations (fixture inputs perturbed by `PERT`); its upper loop matters
  only when the support shrinks by two rows or more, since DLAR1V already
  zeroes the row next to the support it cuts. The `+= oldien` shift needs that
  shrink in a block after the first (`p2_11_2_0_second_block`).
- Value mutants found no test for: the `ndepth > M` boundary (needs a cluster
  that a new representation fails to split), the exact-equality boundaries of
  the Rayleigh-quotient tests (`RESID > tol*gap`, `|RQCORR| > rqtol*|lambda|`,
  `right - left < rqtol*|lambda|`), `usedbs = true` after convergence to
  bisection accuracy and `stp2ii = false` (both change results only when the
  last Rayleigh iterate is not the best one, or through DLAR1V's pivot
  protection). A pool of ~5,000 DLARNV matrices (types 1-8, perturbed
  approximations, subsets, index ranges) did not kill them.
- Mutant hunting worked best by generating a large pool fixture with a copy
  of `test_dlarrv.f90` whose main body loops over generators, then running
  each surviving mutant (`enumerate` from `bin/value-mutants.mjs` plus the
  break-mutants loader) against it, and copying the killing cases into the
  real test. Fill index-array padding with plausible values (the last block
  number after `IBLOCK`) and finite sentinels elsewhere, and check the
  padding, or off-by-one reads stay invisible.

## Complex number handling

- N/A (real routine).
