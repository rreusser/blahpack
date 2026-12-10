---
id: 0168
title: zheevr computes the scaling norm with zlanhe where the reference calls ZLANSY
status: resolved
area: translation
opened: 2026-12-10
resolved: 2026-12-10
---

## Problem

ZHEEVR (zheevr.f line 547) computes `ANRM = ZLANSY( 'M', UPLO, N, A, LDA, RWORK )`, which decides whether the matrix is scaled into [RMIN, RMAX] before the reduction. `lib/lapack/zheevr/lib/base.js` calls `zlanhe( 'max', ... )` instead, and its LEARNINGS note calls zlanhe "the correct function for Hermitian norm". The two differ on the diagonal: ZLANSY takes the complex modulus of A(j,j), ZLANHE only `|DBLE( A(j,j) )|`. So when the input's diagonal has a nonzero imaginary part (which a Hermitian matrix should not, but the routine does not check), the JS norm can be smaller than the reference's, and near the thresholds the JS skips a scaling the reference does (or the reverse with a NaN in an imaginary part, which ZLANSY returns and ZLANHE ignores). The reference's choice may be a quirk, but the translation should follow it (or the divergence should be recorded).

## Evidence

- zheevr.f:547 against lib/lapack/zheevr/lib/base.js:174. Found 2026-12-10 by a scan for reference DLANxx/ZLANxx('M') calls with no matching JS call (ticket 0167 work); zheevr is the only one.
- Not yet shown to change an output: it needs a diagonal whose imaginary part takes ZLANSY above RMAX (about 8e76) while the real parts stay below, run against the reference.

## Reproduce

```bash
grep -n "ZLANSY( 'M'" data/lapack-3.12.1/SRC/zheevr.f; grep -n "zlanhe( 'max'" lib/lapack/zheevr/lib/base.js
```

## Direction

Build that input in test/fortran/test_zheevr.f90 and compare; if the outputs differ, call zlansy (lib/lapack/zlansy exists) as the reference does and update the LEARNINGS note.

## Resolution

zheevr now calls zlansy('max') as the reference does (zheevr.f:547). New Fortran case imag_diag_scale: a 2x2 with A(1,1) = 1e76 + 1e77i, whose ZLANSY norm (~1.005e77) is above RMAX (~8.2e76) while the zlanhe norm (1e76) is not, so the reference scales A. With zlanhe the JS eigenvalues differed from the reference in the last digits; with zlansy they match bit for bit (the test compares W bit for bit and each eigenvector up to a unit-modulus factor, since the vectors come from inverse iteration rather than the reference's MRRR: ticket 0105). The module's LEARNINGS note, which called zlanhe correct, is corrected.
