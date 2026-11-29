---
id: 0136
title: Value mutants survive on the abs and EPS lines of nine base.js files, so they keep their stdlib math imports
status: open
area: tests
opened: 2026-11-29
---

## Problem

`bin/codemod-builtin-math.mjs` replaces stdlib math modules that are JS
builtins (`abs`, `sqrt`, `@stdlib/constants/float64/eps`, …) with the builtins.
In nine `base.js` files the lines it would edit carry value mutants that no
test of the module kills, so CI's value-mutants gate (CONVENTIONS T4a), which
checks a PR's edited `base.js` lines, would fail. The mutants survive on `main`
too: the edit only exposes them. The nine files are listed in the codemod's
`SKIP` table, citing this ticket, and keep their stdlib imports (a stdlib
math dependency left in the published code):

- `lib/lapack/dlasd2/lib/base.js`, `lib/lapack/dlasd7/lib/base.js`: tolerance
  tests at exact equality (`|z| <= tol`, `|d(j) - d(jprev)| <= tol`).
- `lib/lapack/dtgex2/lib/base.js`: the `sa`/`sb` products of the swap test
  can be deleted or misindexed with no test failing.
- `lib/blas/drotmg/lib/base.js`: the `GAMSQ` / `RGAMSQ` rescaling bounds.
- `lib/lapack/dlarrr/lib/base.js`: an `i - 1` index.
- `lib/lapack/dorbdb5/lib/base.js`, `dorbdb6`, `lib/lapack/zunbdb5/lib/base.js`,
  `zunbdb6`: `norm > N * EPS` and `nrmNew <= N * EPS * nrm`.

## Evidence

`node bin/value-mutants.mjs --changed --check` on the codemod's branch
(2026-11-29): 95 mutants, 73 killed, 22 unexplained survivors:

- `lib/lapack/dlarrr/lib/base.js:86`: minus-one-dropped  `i - 1` -> `i`  in `i - 1`
- `lib/lapack/dlasd2/lib/base.js:211`: boundary  `<=` -> `<`  in `Math.abs( z[ offsetZ + (j - 1) * strideZ ] ) <= tol`
- `lib/lapack/dlasd2/lib/base.js:236`: boundary  `<=` -> `<`  in `Math.abs( z[ offsetZ + (j - 1) * strideZ ] ) <= tol`
- `lib/lapack/dlasd2/lib/base.js:241`: boundary  `<=` -> `<`  in `Math.abs( d[ offsetD + (j - 1) * strideD ] - d[ offsetD + (jprev - 1) * strideD ] ) <= tol`
- `lib/lapack/dlasd2/lib/base.js:337`: boundary  `<=` -> `<`  in `Math.abs( DSIGMA[ offsetDSIGMA + strideDSIGMA ] ) <= hlftol`
- `lib/lapack/dlasd2/lib/base.js:350`: boundary  `<=` -> `<`  in `Math.abs( z1 ) <= tol`
- `lib/lapack/dlasd7/lib/base.js:226`: boundary  `<=` -> `<`  in `Math.abs( z[ offsetZ + ( j - 1 ) * strideZ ] ) <= tol`
- `lib/lapack/dlasd7/lib/base.js:249`: boundary  `<=` -> `<`  in `Math.abs( z[ offsetZ + ( j - 1 ) * strideZ ] ) <= tol`
- `lib/lapack/dlasd7/lib/base.js:253`: boundary  `<=` -> `<`  in `Math.abs( d[ offsetD + ( j - 1 ) * strideD ] - d[ offsetD + ( jprev - 1 ) * strideD ] ) <=`
- `lib/lapack/dlasd7/lib/base.js:330`: boundary  `<=` -> `<`  in `Math.abs( DSIGMA[ offsetDSIGMA + strideDSIGMA ] ) <= hlftol`
- `lib/lapack/dlasd7/lib/base.js:346`: boundary  `<=` -> `<`  in `Math.abs( z1 ) <= tol`
- `lib/lapack/dorbdb5/lib/base.js:102`: boundary  `>` -> `>=`  in `norm > N * Number.EPSILON`
- `lib/lapack/dorbdb6/lib/base.js:160`: boundary  `<=` -> `<`  in `nrmNew <= N * Number.EPSILON * nrm`
- `lib/blas/drotmg/lib/base.js:161`: boundary  `<=` -> `<`  in `Math.abs( dd2Local ) <= RGAMSQ`
- `lib/blas/drotmg/lib/base.js:161`: boundary  `>=` -> `>`  in `Math.abs( dd2Local ) >= GAMSQ`
- `lib/blas/drotmg/lib/base.js:171`: boundary  `<=` -> `<`  in `Math.abs( dd2Local ) <= RGAMSQ`
- `lib/lapack/dtgex2/lib/base.js:165`: delete-stmt  `sa = Math.abs( s[ 1 + ( 1 * LDST ) ] ) * Math.abs( t[ 0 ] );` -> `;`  in `sa = Math.abs( s[ 1 + ( 1 * LDST ) ] ) * Math.abs( t[ 0 ] );`
- `lib/lapack/dtgex2/lib/base.js:165`: plus-one-dropped  `1 + ( 1 * LDST )` -> `1 * LDST`  in `1 + ( 1 * LDST )`
- `lib/lapack/dtgex2/lib/base.js:166`: delete-stmt  `sb = Math.abs( s[ 0 ] ) * Math.abs( t[ 1 + ( 1 * LDST ) ] );` -> `;`  in `sb = Math.abs( s[ 0 ] ) * Math.abs( t[ 1 + ( 1 * LDST ) ] );`
- `lib/lapack/dtgex2/lib/base.js:166`: plus-one-dropped  `1 + ( 1 * LDST )` -> `1 * LDST`  in `1 + ( 1 * LDST )`
- `lib/lapack/zunbdb5/lib/base.js:115`: boundary  `>` -> `>=`  in `norm > N * Number.EPSILON`
- `lib/lapack/zunbdb6/lib/base.js:176`: boundary  `<=` -> `<`  in `nrmNew <= N * Number.EPSILON * nrm`

## Reproduce

```bash
node bin/codemod-builtin-math.mjs --dry --all   # with SKIP emptied: these files change
node bin/value-mutants.mjs dlasd2 dlasd7 dtgex2 drotmg dlarrr dorbdb5 dorbdb6 zunbdb5 zunbdb6 --check
```

## Resolution

Kill each survivor with a test that compares with a Fortran fixture at the
boundary (inputs exactly at the tolerance; the GAMSQ/RGAMSQ thresholds;
dtgex2's swap test), which needs gfortran and the reference sources; then
drop the file from `SKIP` and rerun the codemod.
