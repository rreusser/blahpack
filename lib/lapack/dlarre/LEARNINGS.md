# dlarre: Translation Learnings

## Translation pitfalls

- `IN` (block order) is a reserved word in JS; the local is `IN`, not `in`.
- The reference passes `VL`/`VU` to DLARRD both as its bounds and as its outputs `WL`/`WU` (aliased). The JS passes `vl[0]`/`vu[0]` as values and the `vl`/`vu` arrays as `wl`/`wu`. JS `dlarrd` zeroes `wl`/`wu` on entry, where the reference leaves them untouched until it sets them, so on a failing `dlarrd` (other than its INFO = 4 exit, which has set them) `base.js` restores the caller's `vl`/`vu`.
- `IBLOCK`/`INDEXW` are 0-based (S12): the reference's 0 for the entries past MM (loop 14) is -1; `IBLOCK(WBEGIN).EQ.JBLK` compares with `jblk - 1`; `INDL = INDEXW(WBEGIN)` adds 1 back.
- `NSPLIT` is not set for N = 1 (the reference returns before DLARRA): it stays 0.
- The MAXTRY loop's `GO TO 83` exit skips `INFO = 2`: a `norep` flag guards the post-loop return (break-mutants equivalence recorded).
- A singleton block whose eigenvalue lies within PIVMIN above VL is kept by DLARRE (`D > VL`) and dropped by DLARRD (`VL < D - PIVMIN`); the eigenvalue lists then disagree and the reference stores the singleton over the next block's first slot. Faithfully reproduced (fixture `misaligned_singleton`).

## Dependency interface surprises

- `dlasq5` takes `tau` by value, but the reference's TAU is in/out (DLASQ5 zeroes it when TAU < EPS*(SIGMA+TAU)/2) and DLASQ3 updates SIGMA with it. So `dlasq2` differs from the reference in the last bits on some inputs (fixture `glued_all`). Reported; the test compares that case's `w`, `WERR`, `WGAP` to a few ulps and says why.
- V8's `Math.log(3)` is one ulp below the reference libm's correctly rounded `LOG(3D0)` (also 14, 48, 74, ...). The dqds error bound `RTOL = LOG(DBLE(IN))*4*EPS` then differs, so `WERR`/`WGAP` of dqds blocks of order 3 differ by about an ulp.
- `dlarrc`, `dlarrk` take length-1 typed arrays for their scalar outputs; module-level scratch avoids per-call allocation (X12).

## Missing automation

- `bin/gen-benchmark.mjs` reports `unsupported param types: range:'all'` for a JSDoc literal-union type `('all'|'value'|'index')`; the benchmarks were generated with the type temporarily written `{string}`. Its inputs also leave `dlarre` returning INFO = 2 (in-place `d`/`e` are not restored between iterations).

## Coverage gaps

- The fudged Gerschgorin shift for a left shift (`idum === MAXTRY - 1`, `sgndef === ONE`) and the INFO = 2 exit are reached only with `MAXTRY` lowered (`importWithConstants`); `bin/coverage.mjs` does not credit those imports.
- A rejected first bisection shift is rare: fixture `retry_bisect_left` (found by random search) is one. No input found makes TAU matter beyond its first term (`WERR` larger than the half gap, `2*EPS*|SIGMA|` larger than the dqds increment) or rejects two shifts in a row, so four TAU mutants (value-mutants lines 427, 433, 436, 484) survive.
- Rejected dqds shifts come from singular positive semidefinite matrices (`T = B^T B` with a zero on B's diagonal), where the Gerschgorin-side shift lands on the zero eigenvalue and rounding makes `L*D*L^T` indefinite.

## Complex number handling

N/A (real routine).
