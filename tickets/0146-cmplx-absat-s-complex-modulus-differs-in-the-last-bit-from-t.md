---
id: 0146
title: cmplx.absAt's complex modulus differs in the last bit from the reference's ABS (hypot)
status: open
area: base
opened: 2026-12-06
---

## Problem

Ticket 0142 moved translations of complex `ABS` and `DLAPY2` to `hypot` from `lib/util.js`, which matches gfortran's runtime `ABS(Z)` (libm `cabs`/`hypot`). Sites that call `cmplx.absAt` (`lib/cmplx.js`, `mx * sqrt( 1 + (mn/mx)^2 )`) were not part of that sweep. That formula is safe against underflow and overflow, but it differs from the reference in the last bit for ordinary inputs. Where the modulus feeds a threshold, the difference can grow: ztrsyl's `SMIN = EPS * ZLANGE( 'M', … )` comes out one ulp off, and an exactly singular pivot perturbed to SMIN then changes the solution by 8% of its norm.

## Evidence

- |2.6925073999222928e+57 + 1.6816266569090004e+57 i|: gfortran's runtime ABS (inside ZLANGE) and `util.hypot` give `0x4BE02EEB2FBD5E1C`; `cmplx.absAt` (and `Math.hypot`) give `…1D`. A constant-folded `ABS` of a literal in gfortran gives `…1D` (MPFR), but the reference runs the libm call.
- ztrsyl's reference battery (ticket 0110, 2026-12-06): 7 of 145 cases with INFO = 1 differ from the reference in C, by a few ulps normwise and by 8% in `battery_27_f2r1_CN-1`. With zlange computing its modulus by `util.hypot`, all 145 match bit for bit. `lib/lapack/ztrsyl/test/test.strided.js` lists them in `MODULUS_CASES` and compares them more weakly; empty it when this is fixed.
- `grep -rl "cmplx.absAt" lib/*/*/lib/base.js` lists 24 modules: zgbsvx, zgetc2, zhetri_rook, zhetri, zlangb, zlanht, zlantr, zgesc2, zlanhb, zlanhs, zlarfgp, zlatdf, zhptri, zlangt, zlantp, zlaqps, zhetri2x, zlange, zlansb, zlantb, zlapll, zlaqp2, ztrsna, ztgsen. Each site has to be checked against the reference line it translates: `ABS` of a complex → `hypot`; `DCABS1` and `DLAPY2` sites differ.

## Reproduce

```bash
node --input-type=module -e "
import { hypot } from './lib/util.js';
import cmplx from './lib/cmplx.js';
const re = 2.6925073999222928e+57, im = 1.6816266569090004e+57;
console.log( hypot( re, im ), cmplx.absAt( new Float64Array( [ re, im ] ), 0 ) );"
# 3.17450221481467e+57 3.1745022148146705e+57
```
