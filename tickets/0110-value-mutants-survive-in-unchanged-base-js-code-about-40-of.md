---
id: 0110
title: Value mutants survive in unchanged base.js code: about 40% of a 55-module sample, with no test or equivalence proof
status: open
area: tests
opened: 2026-11-27
---

## Problem

`bin/value-mutants.mjs` (CONVENTIONS T4a; ticket 0093) gates only the `base.js` lines a PR adds or changes. In code no PR has touched since, most modules have mutants that survive their own tests: a `± 1` dropped, a count argument one short, `<`/`<=` or `>`/`>=` swapped, or a statement deleted from a branch, and no test fails. Each one is either code whose result no test checks, or an equivalence nobody has proved. Until they are triaged, a regression in that code passes CI as long as it does not touch a changed line.

## Evidence

- 2026-12-10 (ticket 0138 work, `node bin/value-mutants.mjs --check dlarrf` on all of base.js): two leftovers of the ticket 0058 sweep, which the diff-scoped CI run did not see. (1) The RRR2 `delete-stmt` proof `dlarrf/lib/base.js#a85301551b4f` assumed the right-shift loop leaves `tmp = |work[N-1]|`; the sweep folded that `tmp` into `max2 = maxnum( max2, Math.abs( ... ) )`, so the tests now kill the mutant and the proof was false: removed. (2) Survivor at base.js:206, RRR1's `tmp = Math.abs( dplus[ N-1 ] )` with `N - 1` -> `N`: the out-of-range read is NaN, which `maxnum` now ignores (`Math.max` propagated it), so only a reference case where |DPLUS(N)| dominates RRR1's maximum kills it; none exists yet.

Survey of 2026-11-27, whole-module mode, 55 modules: the 25 that PR #58 touched, plus 30 chosen by hash across BLAS levels 1, 2 and 3, LAPACK drivers and computational routines, real and complex (`ztbmv` … `dspsv`, listed in ticket 0093's evidence).

- 4548 mutants: 2756 killed (60.6%; 72 by timeout), 5 proven equivalent, 1787 survive.
- Survivors by operator: boundary 628 of 961 (65%), delete-stmt 742 of 2308 (32%), count-short 176 of 514 (34%), minus-one-dropped 167 of 542 (31%), plus-one-dropped 74 of 223 (33%).
- Largest: zgsvj0 219 of 493, dgsvj0 206 of 524, zgsvj1 154 of 278, dgsvj1 158 of 301, zlahef 154 of 388, dlatbs 143 of 216, dgeevx 94 of 143, dlarrd 87 of 210, dtgexc 61 of 104, dlarrf 58 of 112, zheevr 42 of 75.
- Classes seen while triaging:
  - **Loop overruns** (`i < N` -> `i <= N`): the extra iteration writes one element past the call's N. Tests that size every array exactly cannot see it, because the write falls off the end of the typed array. zaxpy, dscal and zsyr had this; they now have tests with a longer buffer.
  - **Zero-count guards** (`N <= 0` -> `N < 0`, `m > 0` -> `m >= 0`): usually equivalent, because the guarded code does nothing at the boundary. Each still needs its proof written down; four are recorded in `test/value-mutants.equivalent.json`.
  - **Blocking thresholds** (`nb < K` -> `nb <= K`, `lwork < iws`, `nx < K` in dgeqlf, dsytrf, zhetrd, …): blocked and unblocked paths agree up to rounding, so tolerance tests cannot tell them apart. This is not a proven equivalence. It needs a test that compares bit for bit, or a reference fixture at the threshold.
  - **Self-correcting downstream code**: in zhesvx and dspsvx, copying one row or column too few into X before `*trs` survives, because `*rfs` iterative refinement repairs X.
  - **Branches checked only by `info`**: dgsvj0/zgsvj0/dgsvj1/zgsvj1 and dlatbs survivors cluster in the convergence and scaling branches (ticket 0069's waves found the same tests asserting only `typeof info`).

## Reproduce

```bash
node bin/value-mutants.mjs --summary zgsvj0 dlatbs dgeqlf zhesvx
node bin/value-mutants.mjs dgeqlf          # lists each survivor with its site
```

## Evidence 2026-11-27 (pilot wave: 8 modules, 3 agents)

| Module | Mutants | Survived before | Killed by new tests | Proven equivalent | Left |
|---|---|---|---|---|---|
| dgsvj0 | 524 | 206 | 66 | 75 | 65 |
| zgsvj0 | 493 | 219 | 68 | 80 | 71 |
| dlatbs | 216 | 143 | 111 | 29 | 3 |
| dlarrf | 112 | 58 | 46 | 12 | 0 |
| dlarrd | 209 | 87 | 47 | 25 | 20 |
| zlahef | 379 | 154 | 110 | 35 | 0 |
| dtgexc | 104 | 61 | 50 | 5 | 6 |
| dgeevx | 133 | 94 | 74 | 14 | 6 |

- **Real defects found (each fixed, with a regression test that fails on the old code, and a LEARNINGS entry):**
  - d/z gsvj0, and by extension d/z gsvj1: at N = 0 they wrote SVA(0), outside the array.
  - dlarrd: it went on after DLAEBZ failed to converge, where the reference returns INFO = IINFO. An existing test asserted the wrong output.
  - d/z geevx: an invented N = 1 shortcut returned RCONDV = 1 instead of |A(1,1)|. Existing tests asserted the wrong output.
- **Found and ticketed:** 0118 (DLARRD's reference writes IBLOCK(0)), 0119 (garbled dgeevx/dgeev fixtures), 0120 (dgehrd differs by about 1e-9 on a graded matrix), 0121 (fixtures that don't regenerate).
- **What is left, by class:**
  - **Rounding-level differences** (the largest class). The JS ddot groups terms in blocks of 5 and dnrm2 has a four-accumulator fast path, while the reference adds left to right, so no bit-exact oracle exists for M ≥ 4.
  - Exact float-equality thresholds.
  - Convergence bookkeeping that cannot change the result.
  - Error paths no input reaches.
  - Deletions of `sumsq = 1`, which only differ after NaN, and the JSONL fixtures cannot hold NaN.
- **Cost:** about 1.24M agent tokens for 8 modules, about 155k per module, and roughly 245 to 530 new Fortran reference cases per large module.
- **What would make the rest cheap (tooling):**
  - Compare reference fixtures bit for bit (`Object.is`): the pilot's modules all match gfortran -O2 exactly.
  - A test-only reference-order summation mode for ddot and dnrm2.
  - A fixture format that can hold NaN and Inf.
  - A padding helper that runs every fixture case with LD > N, offset and strided vectors, and sentinels.
  - Exact-threshold input generators (0, ±1, dyadic values, SMLNUM, BIGNUM, eps).
  - A mutant-explorer script that fuzzes one mutant against the original and emits the first input that tells them apart as a Fortran case.

## Evidence 2026-12-05 (whole corpus)

`node bin/value-mutants.mjs --all --json --jobs 7` at 0769b9f853, whole-module scope, about 2 h on 8 cores. First run over every module; the earlier figures are a 55-module sample.

- 918 modules, 69,006 mutants: 47,930 killed, 296 proven equivalent, **20,780 unexplained survivors (30.1%)**.
- 834 of the 912 modules with mutants have at least one survivor; in 177, at least half survive.
- By package: BLAS 444 of 3,421 (13.0%), LAPACK 19,924 of 64,461 (30.9%), ARPACK 412 of 1,124 (36.7%).
- By operator: boundary 7,929 of 12,595 (63.0%; many are zero-count guards, likely equivalent but unproven), minus-one-dropped 3,063 of 10,192 (30.1%), delete-stmt 6,867 of 29,212 (23.5%), plus-one-dropped 1,210 of 5,914 (20.5%), count-short 1,711 of 11,093 (15.4%).
- Most survivors: dsbgst 538/931, zlatps 271/381, zlatrs 261/367, zlatbs 257/368, zlanhf 245/531, zlahef_rook 225/480, dlaqtr 224/466, dtrevc 217/470, zlahef_rk 213/456, zsytf2_rk 185/364, dhgeqz 171/490, zhbgst 160/1044, zsytri2x 159/345, zhetf2_rk 158/322, dgsvj1 156/301.
- Highest rate (≥ 20 mutants): the iterative-refinement family (`*rfs`, `*la_*rfsx_extended`) at 69–80% (ztbrfs 43/54, zporfs 29/37, zgerfs 32/41, zla_porfsx_extended 57/75), dlacon/zlacon 75%, dgees 80/106, dgeev 91/135. The refinement routines' outputs are backward errors and error bounds, which the `max(|expected|, 1)` comparators do not check (ticket 0145); fixing those comparators first should kill many of these.
- Scaled triangular solvers (z/d latrs, latbs, latps): 56–71%, nearly all deleted statements in the overflow-scaling branches, which no test input reaches (see ticket 0044).
- User-facing drivers: dgeev 91/135, dgees 80/106, dgges 80/134, dggev 51/111, dsyevr 37/70, zheevr 40/76, dgelss 143/313, dbdsqr 110/318, dlasq2 111/190, dhseqr 24/44, zgeev 35/89, dgels 18/96; dgesv, zgesv and dposv 0.
- **Not measured then:** dgesvd, zgesvd and dlaqr0 (`worker exit null`); measured 2026-12-05 below.
- At the pilot's cost (about 155k agent tokens a module), closing every gap by hand is out of reach; the tooling list above comes first.

Reproduce: rerun the command above (results are cached per module in `.cache/checks/value-mutants/`), or `node bin/value-mutants.mjs --summary <routine>` for one module.

## Evidence 2026-12-05 (after ticket 0145's comparator fix)

Re-run on the 17 refinement routines (`*rfs`, `*la_*rfsx_extended`), the highest-rate family above: 533 of 820 mutants survive, against 596 before ticket 0145 made their comparisons relative. Only 63 more are killed. The bounds are now compared within a factor of 2 (they are not bit-exact, ticket 0133), and most mutants in these routines move FERR/BERR by less than that or are repaired by the refinement iteration itself. Stricter comparison does not close this family. It needs inputs on which refinement takes several steps and the bounds are well above eps, compared bit for bit where the kernels allow (ticket 0133's reference-order summation mode would make that possible).

## Evidence 2026-12-05 (wave 2: the scaled triangular solvers)

Each module got dlatbs's reference battery: seeded Fortran cases over every UPLO × TRANS × DIAG × NORMIN across magnitude families that reach the overflow-scaling branches, compared bit for bit (`Object.is`) with x, scale and CNORM in a poisoned unit-stride layout and in a padded, strided, offset layout (row-major too for the full-storage routines), plus `run_given` cases found by fuzzing each surviving mutant against base.js and confirmed against the Fortran. 5 agents, about 1.07M tokens in all.

| Module | Mutants | Survived before | Killed by new tests | Proven equivalent | Left |
|---|---|---|---|---|---|
| dlatps | 225 | 144 | 112 | 29 | 3 |
| dlatrs | 225 | 126 | 94 | 32 | 0 |
| zlatrs | 367 | 261 | 213 | 45 | 3 |
| zlatps | 381 | 270 | 223 | 47 | 0 |
| zlatbs | 370 | 257 | 213 | 43 | 1 |

- **Real defect found and fixed:** zlatbs's lower no-transpose update took xmax from `i = j + izamax( N - j - 1, … x[ j + 1 ] … )`, one entry before the maximum (the reference has `I = J + IZAMAX( N-J, X( J+1 ), 1 )`), so the careful solve skipped rescalings the reference makes: battery case 721 returned scale 0.956 where the reference returns 4.8e-293. Both branches now add the `+ 1`, as dlatbs, zlatrs and zlatps already did (LEARNINGS.md, 2026-12-05).
- **Rounding, not a defect (ticket 0133):** dlatrs's unscaled path calls the blocked JS dtrsv, which sums in a different order from the reference; about 197 of its 576 family cases take that path, and the test compares x there with JS dtrsv bit for bit and with the reference to 1e-13 normwise. Every scaled-path case of all five modules matches the reference bit for bit. Complex division (ticket 0143) never showed: the careful paths divide with zladiv.
- **Left (7) are the same two shapes as dlatbs's 3:** deleting `grow = min( 1, … )` in the unit no-transpose growth bound (forces the careful path, which gives the same bits unless a guard fires while grow > SMLNUM, a rounding edge no search reached) and `tjj < 1` → `<=` in the transpose paths (differs only if |x_j| exceeds BIGNUM at a pivot of modulus exactly 1, which the CNORM guard prevents short of rounding). No proof under rounding and no input yet.
- Two zlatps proofs hold only for finite inputs and say so (a NaN column norm, Inf/Inf), which the JSON fixtures cannot carry. zlatrs encodes an Inf CNORM input as -1 in its fixture for the same reason.
- The batteries add 3.9 MB of fixtures across the six modules (dlatbs's 0.4 MB included).
- **Still not measured** at the time: dgesvd, zgesvd and dlaqr0; measured below.

Reproduce: `node bin/value-mutants.mjs --summary dlatps dlatrs zlatrs zlatps zlatbs dlatbs` (1,784 mutants, 1,549 killed, 10 unexplained survivors: the 7 above and dlatbs's 3).

## Evidence 2026-12-05 (the unmeasured drivers)

`worker exit null` on dgesvd, zgesvd and dlaqr0 was the corpus pool's fixed 30-minute limit per module (SIGKILL), not a crash. A corpus run gives each worker one CPU when the pool is full; dgesvd and zgesvd have 1,789 and 1,727 mutants, and dlaqr0's 217 take about 1,440 CPU-seconds (5.1 s tests, 16 per-mutant timeouts). bin/lib/corpus.mjs now kills a worker only after 30 minutes without a heartbeat, value-mutants beats after each mutant, and the error names the cause (no progress, a signal, or the exit code). Measured (26.6 min for the three):

| Module | Mutants | Survived |
|---|---|---|
| dgesvd | 1,789 | 514 (29%) |
| zgesvd | 1,727 | 466 (27%) |
| dlaqr0 | 217 | 111 (51%) |

- dgesvd and zgesvd: the 20 solve paths have 10–30% survivors each. The setup before them has most: 165 of 200 (dgesvd) and 137 of 178 (zgesvd), in the workspace-size computation (MAXWRK/MINWRK for each path), which no test compares with the reference's LWORK query.
- dlaqr0 is the worst of the three (51%), like its sibling dlaqr4.

Reproduce: `node bin/value-mutants.mjs --summary dgesvd zgesvd dlaqr0`.

## Evidence 2026-12-05 (SVD driver workspace and scaling)

dgesvd and zgesvd now test `computeWorkSize` and `computeMinWorkSize` against the reference on all 735 recorded calls each (`data/fortran-lwkopt.json`, the LWORK = -1 optimum; `data/fortran-lwmin.json`, the smallest LWORK accepted). The JS already matched every row. A second test runs a matrix scaled by 2^-600 and 2^600 (below SMLNUM, above BIGNUM) and checks that s scales exactly and U, VT do not change; deleting either rescale branch now fails it.

| Module | Survived before | After |
|---|---|---|
| dgesvd | 514 | 456 |
| zgesvd | 466 | 420 |

- **The workspace helpers keep most of the setup survivors** (about 105 in dgesvd, 85 in zgesvd): `lworkOrgbr` and the `max( … )` terms feeding MAXWRK. Each is either a term another always dominates at this port's fixed ILAENV block sizes, or a branch its call sites never reach (`apply-Q` is always called with M >= K). These need equivalence proofs, not tests.
- The rest (about 350 in dgesvd, 330 in zgesvd) are spread over the 20 solve paths, many of them `count-short` on callee dimensions; not yet triaged.

Reproduce: `node bin/value-mutants.mjs --summary dgesvd zgesvd`.

## Evidence 2026-12-06 (quasi-triangular solvers)

dlaqtr, dtrevc and dtrsyl now have reference batteries in the dlatbs style: real Schur-form T (2×2 blocks first, middle, last, none, several) over every flag combination, input families from well conditioned to entries near SMLNUM and BIGNUM, plus `run_given` cases each aimed at one mutant. Each case is compared with the Fortran bit for bit in a poisoned unit-stride layout and again in a padded strided layout.

| Module | Mutants | Survived before | Killed by new tests | Proven equivalent | Left |
|---|---|---|---|---|---|
| dlaqtr | 466 | 224 | 203 | 21 | 0 |
| dtrevc | 470 | 217 | 184 | 33 | 0 |
| dtrsyl | 652 | 148 | 44 | 104 | 0 |

- Two defects found and fixed (LEARNINGS 2026-12-06): dtrevc hoisted SMLNUM = UNFL/ULP to module scope where the reference uses UNFL·(N/ULP), so every perturbation and overflow threshold was N times too small; dlaqtr regrouped a three-term sum in the complex no-transpose 2×2 update.
- dtrevc's HOWMNY = 'B' outputs (back-transformed by dgemv) differ from the reference by up to 1.5 ulps (ticket 0133); only those are compared to 4 ulps, everything else bit for bit.
- Still to do in this family: dlaln2 (53 of 193 survive) and dlasy2 (23 of 116), the small block solvers all three call.

Reproduce: `node bin/value-mutants.mjs dlaqtr dtrevc dtrsyl dlaln2 dlasy2`.

## Evidence 2026-12-06 (block solvers, dsbgst, rk factorizations)

Second wave of reference batteries, same method (seeded Fortran families over every flag combination, `run_given` cases per mutant, bit-for-bit comparison in a poisoned layout and a strided one).

| Module | Survived before | Killed by new tests | Proven equivalent | Left |
|---|---|---|---|---|
| dlaln2 | 53 | 40 | 13 | 0 |
| dlasy2 | 23 | 18 | 5 | 0 |
| dlanv2 | 28 | 26 | 2 | 0 |
| dsbgst | 538 | 468 | 70 | 0 |
| dsytf2_rk | 102 | 59 | 43 | 0 |
| dlasyf_rk | 70 | 42 | 28 | 0 |
| dsytrf_rk | 15 | 9 | 6 | 0 |

- One defect found and fixed (LEARNINGS 2026-12-06): dsbgst's upper phase-1 rotations were generated from the wrong column of AB, so C and X were wrong by O(1) for UPLO = 'U', KB >= 2, N >= about 4·KA. The old tests stopped at N = 8. dsbgv and dsbgvx inherited it.
- dlasyf_rk (16 of 129 cases, up to 0.58 ulp of the largest entry) and dsytrf_rk (7 blocked cases at N = 65–67, up to 45 ulps through pivot growth) differ from the reference only through dgemv's summation order (ticket 0133); with the reference-order dgemv every case matches. Only those cases are compared to a tolerance, on A and E only.
- dsytrf_rk's blocked path only runs for N > 64 (ilaenv NB = 64); its blocked cases use N = 65–70 built from an exact integer formula the test rebuilds.

Reproduce: `node bin/value-mutants.mjs dlaln2 dlasy2 dlanv2 dsbgst dsytf2_rk dlasyf_rk dsytrf_rk`.

## Evidence 2026-12-06 (twins: blocked eigenvectors, complex solvers, zhbgst, complex rk)

Third wave of reference batteries, each built from its twin's.

| Module | Survived before | Killed by new tests | Proven equivalent | Left |
|---|---|---|---|---|
| dtrevc3 | 113 | 72 | 41 | 0 |
| ztrevc | 36 | 27 | 9 | 0 |
| ztrevc3 | 36 | 22 | 14 | 0 |
| ztrsyl | 51 | 47 | 4 | 0 |
| zhbgst | 160 | 90 | 70 | 0 |
| zsytf2_rk | 185 of 364 | (the fix rewrote the 2×2 update: now 358 mutants, 313 killed) | 45 | 0 |
| zlasyf_rk | 82 | 52 | 30 | 0 |
| zsytrf_rk | 15 | 9 | 6 | 0 |

- Defects found and fixed (LEARNINGS 2026-12-06): zsytf2_rk's 2×2 update in zsytf2's folded form, which underflowed at extreme magnitudes; zlasyf_rk's `-CONE` as (-1, +0); zhbgst's rank-2 grouping; zlartv's grouping of c·x + s·y, which every caller (zhbgst, zhbtrd, zgbbrd) inherited.
- ztrsyl: 7 of 145 cases differ through zlange's modulus (`cmplx.absAt`), ticket 0146; compared normwise until it is fixed.
- dtrevc3: the unblocked back-transform differs by up to 2 ulps in 40 of 166 HOWMNY = 'B' cases through dgemv (ticket 0133); the blocked dgemm path matches bit for bit.
- The `(-1, +0)` constant appears in 78 other modules: ticket 0147.

zlartv's own tests killed neither of its 2 mutants; it now has a bit-for-bit reference case with sentinels (1 killed, 1 proven).

Reproduce: `node bin/value-mutants.mjs dtrevc3 ztrevc ztrevc3 ztrsyl zhbgst zsytf2_rk zlasyf_rk zsytrf_rk zlartv`.
