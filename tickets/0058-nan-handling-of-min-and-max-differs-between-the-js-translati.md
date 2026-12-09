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
- 2026-12-09 (branch nan-minmax-0058): rule CONVENTIONS X9 (MAX/MIN of floating-point values use `maxnum`/`minnum`), enforced by `bin/minmax-sites.mjs` (each module's tests run with every `Math.max`/`Math.min` in its `base.js` recorded; a site that sees a non-integer argument fails). The whole corpus has 704 such sites in 149 modules; `bin/codemod-minmax.mjs` converted all of them, and 87 modules pass every per-module gate unchanged and are converted in this branch. Benchmarks in `docs/nan-minmax.md`: no measurable cost except the `dlasq5` dqds sweep (`dlasq1` 1.77× slower at N = 1000), which keeps the builtins as the documented exception.
- 2026-12-09 (branch nan-minmax-0058b): the other 62 modules converted, each with reference tests or proofs for every mutant its changed lines left; `dlasq2`–`dlasq6` index `z` directly, which removed the measured cost of the helpers (ticket 0164); 27 modules called `Math.max`/`Math.min` through an alias (`const max = Math.max;`) that hid their calls from the runtime check, now direct calls, and `bin/minmax-sites.mjs` fails any indirect reference. The runtime check sees only calls a test reaches; per-module audits against the Fortran found and converted about 90 more float sites that no test reached or that were written as comparisons (`if ( x > s ) { s = x; }`), in the 92 modules of this branch. Found along the way: the `dlasq5`/`dlasq6` early-return zeroing (fixed), ticket 0059 (resolved), tickets 0164, 0165, 0166.

## Left to do

The same audit for the routines outside that branch. A count of each routine's floating-point MAX/MIN calls in the Fortran (from a parse of the reference) against `maxnum(`/`minnum(` calls in its `base.js` still comes out short for 73 routines (Fortran float calls / JS helpers / JS builtins):

dgbrfs 3/2/6, dgbsvx 9/3/3, dgeequ 14/8/0, dgesvx 8/0/0, dggev 4/2/3, dggevx 4/2/4, dhseqr 2/0/2, dla_gbrfsx_extended 6/0/0, dla_gerpvgrw 3/1/0, dla_lin_berr 1/0/0, dla_porpvgrw 6/1/0, dla_syrpvgrw 14/1/1, dlaln2 7/6/1, dlapy2 2/0/2, dlaqr3 4/0/3, dlartgp 3/0/0, dlas2 5/2/5, dlasyf 4/2/2, dpbequ 2/0/0, dpbsvx 4/2/0, dpoequ 2/0/0, dporfs 3/2/1, dppequ 4/0/0, dppsvx 4/2/0, dptrfs 3/2/1, dsbevx 1/0/1, dspevx 1/0/1, dsprfs 3/2/1, dstevr 1/0/1, dstevx 1/0/1, dsyevr 1/0/3, dsyevx 1/0/3, dsyrfs 3/2/1, dtgex2 2/0/0, zgbrfs 3/2/6, zgbsvx 9/0/2, zgeequ 14/8/0, zgesvx 8/0/0, zgtrfs 3/2/1, zhbevx 1/0/1, zheevr 1/0/3, zheevx 1/0/3, zherfs 3/2/1, zhpevx 1/0/1, zhprfs 3/2/1, zhseqr 2/0/2, zla_gbrcond_c 2/0/4, zla_gbrcond_x 2/0/4, zla_gbrfsx_extended 6/0/0, zla_gercond_c 2/0/0, zla_gercond_x 2/0/0, zla_gerpvgrw 3/1/0, zla_hercond_c 2/0/0, zla_hercond_x 2/0/0, zla_herfsx_extended 6/0/0, zla_herpvgrw 14/1/1, zla_lin_berr 1/0/0, zla_porcond_c 2/0/0, zla_porcond_x 2/0/0, zla_porfsx_extended 6/0/0, zla_porpvgrw 6/1/0, zla_syrcond_c 2/0/0, zla_syrcond_x 2/0/0, zla_syrpvgrw 14/1/1, zlasyf 4/2/2, zpbequ 2/0/0, zpbsvx 4/1/1, zpoequ 2/0/0, zporfs 3/2/1, zppequ 4/0/0, zptrfs 3/2/1, zsprfs 3/2/1, ztrrfs 3/2/1

The count is a heuristic (one JS loop can stand for several Fortran statements, and the reference itself writes some maxima as IF tests), so each needs the per-site check: list the Fortran's float MAX/MIN, find each one's JS, convert what isn't `maxnum`/`minnum` (comparisons included), and add a reference test that reaches it. Patterns seen so far: the `*rfs` routines at 3/2/1 miss the SAFE1 branch of the backward error, which no test reaches; the `*equ` routines write RCMAX/RCMIN as comparisons; the `zla_*`/`dla_*` extra-precise refinement helpers have none converted.

## Reproduce

```bash
grep -rc "Math.min\|Math.max" lib/lapack/base/*/lib/base.js | awk -F: '{s+=$2} END {print s}'
```
