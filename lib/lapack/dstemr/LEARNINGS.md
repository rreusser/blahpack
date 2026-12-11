# dstemr: Translation Learnings

## Translation pitfalls

- `IN` (a block size) is a JS reserved word: renamed `inn`.
- `IBLOCK`, `ISPLIT`, `INDEXW` from `dlarre` are 0-based in IWORK; the TRYRAC
  loop compares `IBLOCK(WEND+1) == JBLK` (1-based JBLK), so read
  `IWORK[...] + 1`. DLARRJ's `OFFSET = INDEXW(WBEGIN) - 1` is the raw 0-based
  value; `IFIRST`/`ILAST` are `+ 1`.
- With `M = 0` the reference's TRYRAC loop bound `IBLOCK(M)` reads an unset
  IWORK entry (garbage in the Fortran test): skip the loop (no effect).
- The N = 2 path writes `E(2)` (the caller's `e[1]`) as swap scratch, as the
  reference does.
- The module-level `R1`/`R2` (X12) keep their values between calls: a test
  that runs the no-vectors N = 2 case right after the same matrix with vectors
  cannot see a missing `dlae2` call. Order the tests so the previous call had
  another matrix.
- The reference fixture's `WORK(1)`/`IWORK(1)` after a failed call (INFO > 0)
  is whatever DLARRE left (1-based ISPLIT(1)); JS holds the 0-based value.
  Compare it only for INFO = 0.

## Dependency interface surprises

- `dlarre` takes `vl`/`vu` as length-1 in/out arrays (overwritten with the
  spectrum bounds for `'all'`/`'index'`) and `nsplit`, `m`, `pivmin` as
  length-1 arrays; `dlarrv` takes `vl`, `vu`, `pivmin` as plain numbers.
- `dlarrj` takes `w`/`WERR` from the block's first eigenvalue plus a 1-based
  `offset`, like `dlarrb`.
- `dlae2`/`dlaev2` return their outputs in length-1 arrays.

## Missing automation

- `bin/gen-benchmark.mjs` rejects the literal option types `lint:spec-jsdoc`
  requires (`{Layout}`, `{('no-vectors'|'compute-vectors')}`): generated with
  the tags temporarily read as `{string}`.
- `bin/gen_test_ts.js` takes the first `(` after `interface Routine` as the
  signature, so parentheses in the `@param` text of `docs/types/index.d.ts`
  break it, and a one-line signature yields one parameter; `test.ts` was
  written by hand.
- `node bin/codemod-spec/prologue.cjs` leaves the previous prologue
  statements in place when a spec override changes a check's text: the
  stale copies had to be deleted by hand.

## Coverage gaps

- `INFO = 10 + |iinfo|` (DLARRE failure) is not reached: no input found. A
  NaN on the diagonal makes the reference loop forever (in DLARRD's bisection),
  so it cannot serve as a fixture.
- `INFO = 20 + |iinfo|` is reached by glued W21+ blocks (DLARNV seed 70, from
  dlarrv's test), where DLARRF finds no new representation (INFO = 22).
- Value mutants needed targeted inputs: eigenvalues exactly at the ends of a
  value range (N = 1, 2), equal eigenvalues (N = 2), a huge last diagonal
  element (scaling from dlanst over all N rows), a matrix that fails DLARRR
  only in its last row, a split graded matrix whose first block has no
  eigenvalue in the range, a subnormal matrix of order 60 (DLARRJ's iteration
  limit comes from the scaled norm), a one-block matrix whose eigenvalues come
  out of DLARRE unsorted (from zstemr's test), and `w` past `m` (the no-vectors
  shift loop's bound).

## Complex number handling

- N/A (real routine).
