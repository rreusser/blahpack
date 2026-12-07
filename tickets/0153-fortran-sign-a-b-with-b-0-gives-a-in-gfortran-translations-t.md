---
id: 0153
title: Fortran SIGN( A, B ) with B = -0 gives -|A| in gfortran; translations take -0 as positive
status: open
area: base
opened: 2026-12-07
---

## Problem

gfortran's `SIGN( A, B )` is `copysign( |A|, B )`: with `B = -0` it returns `-|A|` (a program printing `SIGN( 2D0, -0D0 )` gives -2). Translations write it as `( Math.sign( b ) || 1.0 ) * Math.abs( a )`, `b >= 0 ? |a| : -|a|` and similar forms, all of which take -0 as positive. Where a routine sees a -0, which gfortran's complex division and square root now produce in the JS as in the reference (tickets 0143, 0149, 0152), the result takes the other sign: a Householder `BETA` of the opposite sign, and from it reflectors and Schur vectors that differ from the reference's.

The fix is one `sign( a, b )` helper in `lib/util.js` (copysign semantics, `b < 0 || Object.is( b, -0 )`), a sweep of the reference's SIGN sites, and a lint rule against the hand-written forms.

## Evidence

- zlarfg: `BETA = -SIGN( DLAPY3( ALPHR, ALPHI, XNORM ), ALPHR )` is `-( Math.sign( alphr ) || 1.0 ) * ...` (lib/lapack/zlarfg/lib/base.js, two sites). zlahqr on n = 3, H(1,1) = (-0, -0), H(2,1) = (2, -0), H(1,2) = (3, -0), H(2,2) = (-1, 0), H(3,2) = (0.5, -0), H(2,3) = (-0, 0) gives V2 = -0.5 where gfortran gives 0.5. This was the one mismatch left in about 33,000 random zlahqr cases checked against a gfortran driver during the ticket 0149 work (2026-12-07).
- The `Math.sign( x ) || 1` form is in 6 modules (dlarfg, dsteqr, dsterf, zsteqr, zlarfg, zlarfgp); the `x >= 0 ? a : -a` forms are not counted yet.
- The reference has 231 non-comment lines calling SIGN.

## Reproduce

```bash
grep -rnE "Math\.sign\( [^)]*\) \|\| 1" lib --include=base.js
grep -rnE "SIGN\(" data/lapack-3.12.1/SRC/*.f data/lapack-3.12.1/BLAS/SRC/*.f | grep -v ":\*" | wc -l
```
