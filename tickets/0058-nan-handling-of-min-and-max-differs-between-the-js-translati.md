---
id: 0058
title: NaN handling of MIN and MAX differs between the JS translations and the gfortran reference
status: resolved
area: base
opened: 2026-11-20
resolved: 2026-12-09
---

## Problem

Fortran's MIN and MAX with a NaN argument are processor-dependent, and gfortran, which generates the reference fixtures, often returns the non-NaN operand. The translations use `Math.min`/`Math.max`, which always propagate NaN. On inputs containing NaN, a JS routine can therefore take a different branch than the reference, and reference paths may be unreachable in JS (or the reverse). No test or check compares NaN behaviour with the reference.

## Evidence

- `dlasq5` computes DMIN with `Math.min`. `dlasq3`'s branch choice (labels 80 vs 90) then depends on whether NaN propagates, so the NaN-input test added for `dlasq3` (2026-11-20, ticket 0045) relies on JS's propagation and says so. A proof in `test/break-mutants.equivalent.json` also relies on it (ticket 0057).
- Likely widespread: `Math.min`/`Math.max` replace MIN/MAX throughout the corpus.
- 2026-12-07 (ticket 0152 sweep, ztgevc): at the fixture flags (`-O2 -ffp-contract=off`, arm64, GCC 16.1) gfortran compiles `MAX` to `fmaxnm`, which returns the non-NaN operand of a quiet NaN in either order (also at -O0). ztgevc( SIDE = 'L', HOWMNY = 'A' ) with S = [[1, NaN+1i],[0, 2]], P = [[1, 0.5],[0, 1]] returns VL(:,1) = [(1,0), (NaN,NaN)] in the reference; the JS `XMAX = Math.max( XMAX, ABS1( WORK ) )` propagates NaN, `xmax > safmin` is false, and the column is zeroed ([0, 0]). Caveat: GCC drops a `MAX` it can prove has a non-negative operand (`MAX( 0.0D0, ABS( X )+ABS( Y ) )` returned NaN at -O2), so the behavior depends on the call site.
- 2026-12-09 (ticket 0052): fixed in `dbdsqr`, `zbdsqr`, `dtgsja`, `ztgsja` with new `lib/util.js` helpers `maxnum`/`minnum` (IEEE maxNum/minNum). `gfortran -O2 -S` shows every MAX/MIN in these four routines compiled to `fmaxnm`/`fminnm`. In dbdsqr, `Math.max` made THRESH NaN on a NaN input, so the zero E(1) never split the matrix and the JS looped forever (D = [-1, 2, 3], E = [0, NaN]; the reference returns INFO = 0). A 950-input edge sweep now matches the reference. The rest of the corpus still uses `Math.min`/`Math.max`; per the caveat above, each site's codegen has to be checked.
- 2026-12-09 (branch nan-minmax-0058): rule CONVENTIONS X9 (MAX/MIN of floating-point values use `maxnum`/`minnum`), enforced by `bin/minmax-sites.mjs` (each module's tests run with every `Math.max`/`Math.min` in its `base.js` recorded; a site that sees a non-integer argument fails). The whole corpus has 704 such sites in 149 modules; `bin/codemod-minmax.mjs` converted all of them, and 87 modules pass every per-module gate unchanged and are converted in this branch. Benchmarks in `docs/nan-minmax.md`: no measurable cost except the `dlasq5` dqds sweep (`dlasq1` 1.77× slower at N = 1000), which keeps the builtins as the documented exception.
- 2026-12-09 (branch nan-minmax-0058b): the other 62 modules converted, each with reference tests or proofs for every mutant its changed lines left; `dlasq2`–`dlasq6` index `z` directly, which removed the measured cost of the helpers (ticket 0164); 27 modules called `Math.max`/`Math.min` through an alias (`const max = Math.max;`) that hid their calls from the runtime check, now direct calls, and `bin/minmax-sites.mjs` fails any indirect reference. The runtime check sees only calls a test reaches; per-module audits against the Fortran found and converted about 90 more float sites that no test reached or that were written as comparisons (`if ( x > s ) { s = x; }`), in the 92 modules of this branch. Found along the way: the `dlasq5`/`dlasq6` early-return zeroing (fixed), ticket 0059 (resolved), tickets 0164, 0165, 0166.


## Reproduce

```bash
grep -rc "Math.min\|Math.max" lib/lapack/base/*/lib/base.js | awk -F: '{s+=$2} END {print s}'
```

## Resolution

2026-12-09 (branch nan-minmax-0058c). The 73 routines the count flagged were audited site by site against the reference: every floating-point MAX/MIN in them is now `maxnum`/`minnum`, including those written as comparisons, and a reference test reaches each converted site (both mutant gates clean on the changed lines). The audit found six reference disagreements, fixed with tests: `dpoequ`/`zpoequ`/`dpbequ`/`zpbequ`/`dppequ`/`zppequ` (a NaN first diagonal entry), `dlasyf`/`zlasyf` (pivot choice), `dlas2`, `dlaln2`, `dgbsvx`/`zgbsvx` (pivot growth), and one unrelated to NaN: `dgesvx`/`zgesvx`/`zgbsvx` returned FERR as NaN with `FACT = 'F'`. The count still comes out short for 11 routines, each checked and explained: `dgesvx`, `zgesvx`, `dgbsvx`, `zgbsvx` (one helper serves both scale vectors), `dhseqr`, `zhseqr` (the final `WORK(1) = MAX(...)` has no JS counterpart: base.js does not write WORK(1)), `dlaqr3` (its sites are in `dlaqr2`'s shared implementation), `dggev`, `dggevx`, `dla_porpvgrw`, `zla_porpvgrw` (sites already converted, in loops that stand for several Fortran statements). The runtime check's blind spots (unreached sites, comparisons) remain as documented in docs/nan-minmax.md; a new routine's translation is audited by hand.
