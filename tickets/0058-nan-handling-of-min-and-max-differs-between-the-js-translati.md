---
id: 0058
title: NaN handling of MIN and MAX differs between the JS translations and the gfortran reference
status: open
area: base
opened: 2026-11-20
---

## Problem

Fortran's MIN and MAX with a NaN argument are processor-dependent, and gfortran, which generates the reference fixtures, often returns the non-NaN operand. The translations use `Math.min`/`Math.max`, which always propagate NaN. On inputs containing NaN, a JS routine can therefore take a different branch than the reference, and reference paths may be unreachable in JS (or the reverse). No test or check compares NaN behaviour with the reference.

## Evidence

- `dlasq5` computes DMIN with `Math.min`. `dlasq3`'s branch choice (labels 80 vs 90) then depends on whether NaN propagates, so the NaN-input test added for `dlasq3` (2026-11-20, ticket 0045) relies on JS's propagation and says so. A proof in `test/break-mutants.equivalent.json` also relies on it (ticket 0057).
- Likely widespread: `Math.min`/`Math.max` replace MIN/MAX throughout the corpus.
- 2026-12-07 (ticket 0152 sweep, ztgevc): at the fixture flags (`-O2 -ffp-contract=off`, arm64, GCC 16.1) gfortran compiles `MAX` to `fmaxnm`, which returns the non-NaN operand of a quiet NaN in either order (also at -O0). ztgevc( SIDE = 'L', HOWMNY = 'A' ) with S = [[1, NaN+1i],[0, 2]], P = [[1, 0.5],[0, 1]] returns VL(:,1) = [(1,0), (NaN,NaN)] in the reference; the JS `XMAX = Math.max( XMAX, ABS1( WORK ) )` propagates NaN, `xmax > safmin` is false, and the column is zeroed ([0, 0]). Caveat: GCC drops a `MAX` it can prove has a non-negative operand (`MAX( 0.0D0, ABS( X )+ABS( Y ) )` returned NaN at -O2), so the behavior depends on the call site.
- 2026-12-09 (ticket 0052): fixed in `dbdsqr`, `zbdsqr`, `dtgsja`, `ztgsja` with new `lib/util.js` helpers `maxnum`/`minnum` (IEEE maxNum/minNum). `gfortran -O2 -S` shows every MAX/MIN in these four routines compiled to `fmaxnm`/`fminnm`. In dbdsqr, `Math.max` made THRESH NaN on a NaN input, so the zero E(1) never split the matrix and the JS looped forever (D = [-1, 2, 3], E = [0, NaN]; the reference returns INFO = 0). A 950-input edge sweep now matches the reference. The rest of the corpus still uses `Math.min`/`Math.max`; per the caveat above, each site's codegen has to be checked.

## Reproduce

```bash
grep -rc "Math.min\|Math.max" lib/lapack/base/*/lib/base.js | awk -F: '{s+=$2} END {print s}'
```
