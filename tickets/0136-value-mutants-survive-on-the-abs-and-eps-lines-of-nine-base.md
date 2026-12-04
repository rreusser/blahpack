---
id: 0136
title: Value mutants survive on the abs and EPS lines of nine base.js files, so they keep their stdlib math imports
status: resolved
area: tests
opened: 2026-11-29
resolved: 2026-12-04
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


### 2026-12-04: every survivor killed by a Fortran fixture on its boundary

The codemod ran on all nine files and `SKIP` is gone. `node bin/value-mutants.mjs --changed --check`: 36 mutants on the edited lines, 36 killed, 0 unexplained survivors. No equivalence proofs and no bugs: every listed line matches the reference. Each module's tests, lint, `coverage --check` and `break-mutants --check` pass.

Why they survived: the existing fixtures never put an input exactly on a threshold, and their 1e-14 tolerances could not see a sign or a one-TOL difference. The new cases use powers of two so every norm, product and tolerance is exact, and compare bit for bit (signed zeros with `Object.is`).

**Wave A (dlasd2, dlasd7, dlarrr), 2026-12-04.** All ticket survivors on these three files are killed by Fortran-reference fixtures at the exact boundary; no equivalences, no bugs (JS matches dlasd2.f/dlasd7.f/dlarrr.f on every listed line).

- dlasd2 / dlasd7 (5 survivors each: first-pass and main-loop `|z(j)| <= tol`, `|d(j)-d(jprev)| <= tol`, `|DSIGMA(2)| <= hlftol`, `|z1| <= tol`): new fixture `boundary_tol` (ALPHA = BETA = 1, max|D| < 1, so TOL = 8*DLAMCH(E) = 2^-50 for dlasd2, 64*DLAMCH(E) = 2^-47 for dlasd7; sorted D = 0.125, 0.25, 0.25+TOL, 0.875 with Z = TOL, 0.5, 0.5, TOL and Z1 = -TOL) kills the three deflation tests (K changes) and the Z1 test (Z(1) = +TOL vs -TOL). The HLFTOL test is an identity assignment whenever DSIGMA(2) = HLFTOL > 0, so it is only observable at TOL = 0 with DSIGMA(2) = -0: new fixture `zero_tol_signed_zero` (ALPHA = BETA = 0, D = -0, VT(NLP1,NLP1)/VL(NLP1) = -1) kills it (DSIGMA(2), and in dlasd2 D(2), become +0 in the reference) and the Z1 test again. Both new tests compare every output bit for bit (`Object.is`), since the old tests' relative 1e-14 tolerance cannot see TOL vs -TOL.
- dlarrr (`i - 1` in `E(I-1)`): new case D = 1, E = [0.5, 0.6] (INFO = 1; reading E(I) gives 0). Also killed the module's other 4 value survivors (ticket 0110 scope) with threshold cases: SQRT(|D(1)|) = RMIN and SQRT(|D(2)|) = RMIN at |D| = 2^-970, OFFDIG+OFFDIG2 = RELCOND = 0.999, and a tiny D(N+1) that must not be read. dlarrr now has 0 value survivors.
- Side effect of the codemod: the break-mutants equivalence keys of dlasd2, dlasd7 and dlarrr went stale (fingerprints include the edited `Math.abs` lines); re-keyed in test/break-mutants.equivalent.json (proofs unchanged and re-checked).

### Label B: drotmg, dtgex2 (2026-12-04)

**drotmg** (`lib/blas/drotmg/lib/base.js`): the three ticket survivors on the codemod lines 161 and 171 (`Math.abs( dd2Local ) <= RGAMSQ` / `>= GAMSQ`) are killed, and with them the same three on the DD1 lines 135 and 145. Four Fortran cases (`rgamsq_dd1`, `gamsq_dd1`, `rgamsq_dd2`, `gamsq_dd2`) use dx1 = 0, dy1 = 1: then DQ1 = 0, the flag=1 branch runs with DU = 1 exactly and swaps DD1/DD2 exactly, so the scaled value equals RGAMSQ (5.9604645D-8, the same double in JS) or GAMSQ exactly. Asserted bit-exact (`assert.equal`, `deepEqual`) in `test/test.strided.js`. `node bin/value-mutants.mjs drotmg`: 90 mutants, 80 killed, 10 survivors, all outside the ticket lines (94, 101-109, 111: ticket 0110). Line 111 (`dq2 < 0.0` -> `<=`) is cheap for 0110: dx1 = 0 with dq2 underflowing to 0 (dd2 = 1, dy1 = 1e-200) sends the original to flag=1 and the mutant to the zeroing branch.

**dtgex2** (`lib/lapack/dtgex2/lib/base.js`): the four survivors on lines 163/164 (delete `sa = …`, delete `sb = …`, `S(2,2)` -> `S(1,2)` in SA, `T(2,2)` -> `T(1,2)` in SB) are killed. They survived because in general the S and T first columns after the right rotation are parallel, so either choice of left rotation agrees to rounding and the 1e-14 tests cannot tell. Two Fortran cases make one column exactly zero, so the wrong choice fails the weak stability test (INFO = 1, nothing swapped): `swap_1x1_s22_zero` (A = [1 4; 0 0], B = [1 0.5; 0 2]: SA = 0 < SB = 2, T path; the SA-misindex mutant gets |S12 T11| = 4 >= 2 and picks S) and `swap_1x1_t22_zero` (A = [1 0.5; 0 2], B = [1 4; 0 0]: SB = 0 <= SA, S path; the deletion mutants and the SB-misindex mutant (|S11 T12| = 4 > 2) pick T). Asserted bit-exact against the fixture. `node bin/value-mutants.mjs dtgex2`: 328 mutants, 288 killed, 40 survivors, none on a codemod-edited (`Math.abs`/`Math.sqrt`) line (the rest are ticket 0110).

dtgex2 `fastMax` check: `THRESHA = MAX( TWENTY*EPS*DNORMA, SMLNUM )`. gfortran (-O0 and -O2, as run_fortran.sh builds) returns SMLNUM for MAX(NaN, SMLNUM) with NaN first, and `fastMax( NaN, SMLNUM )` returns SMLNUM too (`x > y` false). Same argument order, same result: no change.

Side note: regenerating `test/fixtures/dtgex2.jsonl` with today's gfortran differs from the committed lines in the last digit or two of some entries (e.g. swap_1x1_no_qz A(1,2) -7.09510432126608137E-001 vs committed ...248E-001); only the two new lines were appended, existing lines are untouched.

**dorbdb5, dorbdb6, zunbdb5, zunbdb6 (wave C).** JS lines match the reference (`NORM .GT. N*EPS`, `NORM_NEW .LE. N*EPS*NORM`, EPS = DLAMCH('P') = 2^-52 = Number.EPSILON). All four boundary survivors are killed by new Fortran fixtures that sit exactly on the boundary with powers of two, so every norm and projection is exact:
- dorbdb5:102 / zunbdb5:115 (`>` -> `>=`): case `norm_equals_n_eps`, N = 2, X1 = [-2^-51, 0, 0] (z: [(0, 2^-51), 0, 0]), Q = [e2, e3] (z: [e2, i*e3]); ||X|| = 2^-51 = N*EPS, so the reference skips the scaled branch and returns e1; the mutant returns -e1 (z: (0,1) e1).
- dorbdb6:160 / zunbdb6:176 (`<=` -> `<`): case `norm_new_equals_n_eps_norm`, N = 2, Q = [e1, e2] (z: [i*e1, e2]), X1 = [2^60, 0, 2^9] (z: imaginary parts); ||X|| = 2^60, first projection leaves 2^9 = N*EPS*||X||, reference truncates to zero, mutant keeps 2^9. (Also kills the dorbdb6/zunbdb6 delete-stmt mutants on the two `zero(...)` calls in that branch.)
Tests assert the fixtures bit-exactly (`deepStrictEqual`) in each module's test/test.strided.js. One fixture line appended to each of test/fixtures/{dorbdb5,dorbdb6,zunbdb5,zunbdb6}.jsonl; existing lines untouched (regenerating them here differs at the last-ulp level from the committed ones).

dorbdb5 and zunbdb5's basis search: the reference builds the basis vectors with `X1(J)` and ignores `INCX1` (still so in 3.12.1 and on master); the JS uses the stride. Recorded in each module's `DIFFERENCES.md` (CONVENTIONS X6), with a stride-2 regression test.

## Reproduce

```bash
node bin/codemod-builtin-math.mjs --dry --all   # with SKIP emptied: these files change
node bin/value-mutants.mjs dlasd2 dlasd7 dtgex2 drotmg dlarrr dorbdb5 dorbdb6 zunbdb5 zunbdb6 --check
```

## Resolution

The nine files run through codemod-builtin-math and its SKIP table is removed. Each surviving mutant on the edited lines is killed by a Fortran fixture exactly on its boundary (36 of 36 on the changed lines); no bugs.
