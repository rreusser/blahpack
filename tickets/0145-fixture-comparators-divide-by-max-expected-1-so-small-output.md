---
id: 0145
title: Fixture comparators divide by max(|expected|, 1), so small outputs such as backward errors go unchecked
status: resolved
area: tests
opened: 2026-12-05
resolved: 2026-12-05
---

## Problem

Most fixture tests compare with a helper that computes `|actual − expected| / max(|expected|, 1)` against a tolerance such as 1e-12. For any expected value below 1 that is an absolute tolerance. Outputs that are small by nature are therefore not checked at all: backward errors and error bounds (about 1e-17), rcond near 0, tiny residuals, and small entries of a vector. A value of 5e-17 passes for an expected 8e-17, or for 0. CONVENTIONS T1 asks for a bit-for-bit match, or an invariant with a stated reason. This comparator gives neither for these outputs, and its name ("relative tolerance") says otherwise.

## Evidence

- `grep -rl 'Math.max( Math.abs( expected ), 1' lib/*/*/test/*.js | wc -l` gives 737 files on 2026-12-05.
- Ticket 0144: a change tried there (subtracting A·Y_TAIL in the residual, later dropped) moved zla_gbrfsx_extended's componentwise error bound from 8.04e-17 to 5.07e-17. All of its tests still passed. With the denominator `|expected|` (1 when expected is 0), they failed 3 cases. zla_gbrfsx_extended and dla_gbrfsx_extended now compare that way and match their fixtures bit for bit.
- Made relative in the same way, zla_porfsx_extended and zla_gerfsx_extended fail: Y differs by one ulp and the backward error by 20% (ticket 0133). Their comparators were left alone.

## Reproduce

```bash
grep -rn 'Math.max( Math.abs( expected ), 1' lib/lapack/zla_porfsx_extended/test/test.strided.js
```

## Direction

Compare exactly (CONVENTIONS T1) where the module is bit-exact, and relative to `|expected|` elsewhere. Where an output is noise by nature (a backward error at rounding level above a reordered kernel, ticket 0133), compare an invariant instead, such as `berr <= c·eps`, and say why. A lint rule could flag the `max(|expected|, 1)` denominator. Converting 737 files needs a sweep that reports which modules become exact, which need an invariant, and which expose real bugs.

## Resolution

Every max(|x|, 1) denominator in module tests (914 sites, 882 files; plus dormtr and dlaqr4 by hand) now divides by |x|, with 1 only when x is 0. The new lint rule blahpack/no-unit-floor-tolerance (lint/rules/, enabled for test files, named under T1) keeps it out. Of the 810 modules touched, 717 passed the pure relative comparison unchanged. The other 93 failed only on rounding-level values, and each got the strictest check its outputs meet: (1) array outputs whose mathematically zero or small entries differ by rounding (ticket 0133) compare normwise, each error divided by the array's largest |expected|, keeping each test's tol (76 modules); (2) error bounds and backward errors (ferr, berr, err_bnds_*) agree within a factor of 2, and a bound below eps must stay below eps (16 modules, helper assertBoundClose). Two genuine test defects surfaced: dlarrb's twist_set case passed WGAP(3) = 0 where the Fortran test silently inherited 1.5 from an earlier case (JS and Fortran now both set it; fixture unchanged, now bit-exact), and zsprfs's fixture tests never compared the refined solution X (now compared). No library defect was found. All 3,260 test files of the 810 modules pass.
