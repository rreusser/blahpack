---
id: 0115
title: Some tests build an expected result or bind the return value and never compare it
status: resolved
area: tests
opened: 2026-11-27
resolved: 2026-12-05
---

## Problem

Some tests compute the value they should check, or bind the routine's return value, and then never compare it. Such a test runs the code and asserts less than it appears to. Lint's `no-unused-vars` (ticket 0081) exposed these, and the cleanup removed the dead bindings; nothing in those tests checks the dropped values.

## Evidence

Removed in commit 3d4909f60 (ticket 0081):
- dlaqr3: `Hexp = extractMatrix( tc.H, … )` from the Fortran fixture; the test never compares H with it.
- dlaqr4: `expected = sortedEigs( wrExpected, wiExpected )`, never compared.
- dgesvd: `A_orig = copyArray( … )` in five tests, never used for a reconstruction check.
- zgetrf: `Aorig`, never used.
- zungql: a relative-error `ref`, computed and unused.
- dlaqge (2), dlaqgb (2), zher (1): the routine's return value bound and never asserted.

## Reproduce

```bash
git show 3d4909f60 -- 'lib/**/test/*.js' | grep -E "^-\s+const +(Hexp|expected|A_orig|Aorig|ref|info|ret|result|out|res|r) *=" | head -20
```

## Direction

For each, add the comparison the test was building toward (H against the fixture, a reconstruction from the SVD, the return value against the reference's), and confirm it fails on a broken routine.

## Resolution

Each dead binding now feeds a comparison, or needed none. dlaqr3: the 6x6 and 4x4 fixture tests fed the fixture's output H back in as input; they now build the Fortran inputs and compare H and Z with the reference (1e-13). None of those three cases deflates (nd = 0), so a new test with KBOT < N on a split 50x50 Hessenberg checks Z^T H0 Z = H over the whole matrix; it is the only test that catches a wrong update to the columns right of the window (kcol = kbot + 2, or the horizontal-slab copy deleted, both shared with dlaqr2), which the old suite passed. dlaqr4: the two 20x20 tests now compare WR, WI (and H, Z) with their fixtures, which they never read; the eigenvalues-only test had checked only that outputs were finite, and now catches a 1e-9 error in an AED eigenvalue. dgesvd: the eight tests that kept a copy of A and never used it now check the full reconstruction where U and VT are both returned, and U^T A A^T U = S^2 (or VT A^T A VT^T = S^2) where only one is; deleting Path 2's copy of U into A, or Path 3t's copy of VT into A, now fails them where the old tests passed. dlaqge, dlaqgb (M = 0 and N = 0 quick returns) and zher (N = 1) assert the returned array. zgetrf's 4x4 test already compares the factors with the reference, and zungql's leftover was an unused helper, so neither needed a change.

The KBOT < N test also exposed a wrapper defect, fixed here: dlaqr3.js placed the negative-stride offset of SR and SI by N, where the reference and the spec size them by KBOT (its twin dlaqr2.js already used kbot). The wrapper replay now passes on it; test/harness/LEARNINGS.md records it.
