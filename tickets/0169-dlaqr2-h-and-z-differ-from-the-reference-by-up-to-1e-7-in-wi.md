---
id: 0169
title: dlaqr2: H and Z differ from the reference by up to 1e-7 in windows with small graded subdiagonals
status: resolved
area: base
opened: 2026-12-10
resolved: 2026-12-10
---

## Problem

For 3 of 6000 generated `dlaqr2` inputs, the JS output differs from reference DLAQR2 by up to 1e-7 absolute in H and 1e-8 in Z, on entries of size 0.1–0.5. `ns`, `nd`, SR and SI are bit-identical, and the other 5997 cases agree to 1e-13 relative or better. The differences sit in the rows of the deflation window that are reduced back to Hessenberg form (DGEHRD), and all three windows have small, graded subdiagonals. That points to a rounding difference somewhere, amplified by an ill-conditioned re-reduction, rather than a logic error, but nobody has found where the two diverge. Until someone does, an evaluation-order bug (docs/fortran-evaluation-order.md) can't be ruled out.

## Evidence

- 2026-12-10 (found while strengthening dlaqr2's tests for ticket 0164's value-mutant gate). The battery generator in `test/fortran/test_dlaqr2.f90`:

  | case | N, KTOP, KBOT, NW (JW) | WANTT, WANTZ | spike | window subdiagonal | H max abs diff | Z max abs diff |
  |---|---|---|---|---|---|---|
  | `battery_585` | 10, 1, 10, 9 (9) | 0, 1 | 3.1e-4 | 1e-3 to 9e-3 | 5.0e-8 at (7,10), \|ref\| 0.508 | 6.7e-9 at (1,8), \|ref\| 0.112 |
  | `battery_2177` | 11, 2, 10, 7 (7) | 1, 0 | 0.904 | 3e-6 to 6e-5 | 9.4e-10 at (8,10), \|ref\| 0.133 | not computed |
  | `battery_4335` | 8, 1, 8, 7 (7) | 0, 1 | 2.6e-4 | 3e-4 to 8e-3 | 1.0e-7 at (7,6), \|ref\| 7.2e-3 | 1.0e-8 at (1,7), \|ref\| 0.126 |

  Other parameters: 585 has NH = 9, NV = 3; 2177 has ILOZ = 1, IHIZ = 11, NH = 5, NV = 3; 4335 has NH = NV = 7.

- 2026-12-10 (bisected). An instrumented reference DLAQR2 (gfortran `-O2 -ffp-contract=off -march=armv8-a`, dumps of T and V after each stage) against an instrumented copy of the JS, same inputs and leading dimension 30:
  - After DLAHQR, and after deflation detection and sorting (T, V): bit for bit in all three cases.
  - The first difference is DLARFG of the spike reflector, on a bit-identical input (row 1 of V): BETA and TAU are one ulp apart. Its DNRM2 is the cause: on the same `x`, the reference `dnrm2.f90` gives 9.55652465543254337E-01 (585), 8.52592530746300703E-01 (2177), 8.78661827368651505E-01 (4335), and the JS `dnrm2` 9.55652465543254226e-1, 8.52592530746300814e-1, 8.78661827368651394e-1: one ulp each, from the shipped four-accumulator sum (ticket 0133, documented in dnrm2's README and DIFFERENCES.md).
  - The three DLARF1F then differ by up to 4.4e-16; DGEHRD of these windows (small graded subdiagonals) grows that to 1.0e-7 in T, DORMHR to 7e-8 in V, and the slab updates carry it into H and Z.
  - With `node --import ./bin/exact-mode.mjs` (reference-order dnrm2), every stage and the final H and Z match the reference bit for bit in all three cases. The only other difference, WORK(1) after DLARFG (the JS passes WORK(1) as ALPHA, the reference a separate BETA), is scratch: DLARF1F does not read v(1), DGEHRD overwrites it, and the outputs are identical.
  - So this is not a translation bug: it is ticket 0133's reordering amplified by an ill-conditioned reduction, as 0133 already records for dgehrd (ticket 0120) and dlaqr4 (ticket 0121).

## Reproduce

1. In `test/fortran/test_dlaqr2.f90`, run the battery loop to 6000 (`do icase = 1, 6000`) and delete `if (.not. any(KEEP == icase)) cycle`. The random sequence doesn't depend on `KEEP`.
2. Generate fixtures somewhere other than the real fixture path:

```bash
./test/run_fortran.sh lapack dlaqr2 --output /tmp/dlaqr2-6000.jsonl
```

3. For cases `battery_585`, `battery_2177` and `battery_4335`, run JS `dlaqr2` with the same inputs as the battery test in `lib/lapack/dlaqr2/test/test.strided.js`: H = H0 column-major (LDH = N), Z(i,j) = 1/(i+j) 1-based, T/V/WV of size (N+2)² filled with 7.0 (leading dimension N+2), WORK of length 2000. Compare H and Z with the fixture.

## Resolution

Not a translation bug. Bisected stage by stage against an instrumented reference: the first difference is DNRM2 inside the spike reflector's DLARFG, one ulp from the shipped four-accumulator sum (ticket 0133, a documented divergence), which DGEHRD of these ill-conditioned windows grows to 1e-7. In the exact mode (reference-order dnrm2) all three cases match the reference bit for bit. They are now a regression test (`battery_dnrm2.json`, `test.strided.js`): bit for bit in `npm run test:exact`, within 5e-7 in the default mode, with ns, nd, SR and SI bit for bit in both.
