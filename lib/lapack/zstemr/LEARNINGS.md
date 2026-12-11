# zstemr: Translation Learnings

## Translation pitfalls

- The `IBLOCK`/`INDEXW`/`ISPLIT` partitions of `IWORK` hold 0-based values (written by `dlarre`), so the TRYRAC refinement loop compares `IBLOCK[wend] === jblk - 1`, takes `OFFSET = INDEXW[wbegin-1]` (0-based value = 1-based - 1) and `IFIRST = INDEXW[...] + 1`, and the shift for the no-vectors path is `e[ ISPLIT[ IBLOCK[j] ] ]` with no `- 1`.
- With `M = 0` the reference reads `IWORK(IINDBL+M-1)`, an entry of the `ISPLIT` partition, as the block count; every iteration is then a no-op. The JS uses 0 blocks (equivalence recorded for value-mutants).
- The 2-by-2 path uses `E(2)` as a temporary when swapping `R1`/`R2`: `e[1]` is overwritten with the smaller eigenvalue, an observable output the fixture checks.
- `dlae2`/`dlaev2` write module-level length-1 arrays; deleting a call leaves the previous call's values, so a test must run a 2-by-2 matrix after a different one (value-mutants caught this).
- The reference returns the eigenvalues of a single block unsorted when `dlarre` leaves two nearly equal ones out of order (`NSPLIT = 1` skips the sort): fixture `n11_unsorted_n_a`. The JS reproduces it.
- The `dlarrj` iteration limit depends on the rescaled norm (`TNRM*SCALE`); it binds only for matrices near underflow (subnormal off-diagonal, fixture `n12_subnormal_*`).
- The reference writes `WORK(1) = LWMIN` even at `N = 0` (`LWMIN = 0`); the JS skips it there because a zero-length workspace is valid.

## Dependency interface surprises

- `dlarre` takes `vl`/`vu` as in/out length-1 arrays and overwrites them with spectrum bounds for `'all'`/`'index'`; those bounds then go to `zlarrv` as plain numbers (`WL[0]`, `WU[0]`).
- `dlarrj`'s `offset`, `ifirst`, `ilast` are 1-based and `w`/`WERR` are passed at the block's first eigenvalue (`W(WBEGIN)`).
- `dlarrc` returns its counts through three `Int32Array(1)` outputs; its jobt is `'tridiagonal'`.
- `bin/gen-benchmark.mjs` rejects JSDoc literal-union types (`('all'|'value'|'index')`) and `Layout`; the benchmarks were generated with those types written `{string}` temporarily (as for `dlarre`).
- The spec generator inlines the locals `WL`/`WU`/`IIL`/`IIU` as `( range === 'value' ? vu : 0 )` in the checks -7/-9 and attributes them to `N`; a spec override restates them (`vu <= vl`, ...) on `VU`/`IL`/`IU`, otherwise the prologue has branches no input takes (coverage below 100%).

## Missing automation

- The `INFO = -14` check (`NZC < NZCMIN`) is untranslated by the spec generator (`NZCMIN` is computed by `dlarrc`); it is written by hand in `strided.js` through `nzcMinimum`, exported from `base.js`.

## Coverage gaps

- `INFO = 10+|i|` (`dlarre` failure) and `20+|i|` (`zlarrv` failure) are not reached by any fixture: no input found makes `dlarre` or `zlarrv` fail.
- The reference's `INFO = 3` (`dlasrt` failure) is unreachable (it fails only on invalid arguments); the JS ignores `dlasrt`'s return value.

## Complex number handling

- Only `Z` is complex. The 2-by-2 path and the `N = 1` path write real values with `+0` imaginary parts (gfortran's real-to-complex conversion); `-sn` with `sn = 0` gives a `-0` real part in both. The imaginary zeros `zlarrv` writes have reference signs only in the reference-exact mode (ticket 0152); the tests compare by value otherwise.
