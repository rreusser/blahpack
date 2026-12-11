---
id: 0105
title: dstevr, dsyevr and zheevr replace the reference's DSTEMR/ZSTEMR (MRRR) eigenvector path, which is not translated
status: resolved
area: translation
opened: 2026-11-26
resolved: 2026-12-10
---

## Problem

The reference's DSTEVR, DSYEVR and ZHEEVR compute eigenvectors with DSTEMR/ZSTEMR (the MRRR algorithm) whenever all eigenvalues are wanted (RANGE = 'A', or 'I' with IL = 1 and IU = N) and IEEEOK = 1. DSTEMR and ZSTEMR are not translated, so the JS uses DSTEBZ + DSTEIN on that path too. The eigenvectors are valid but different from the reference's, and ISUPPZ, which DSTEMR fills, is not filled the reference's way.

How it is permitted: nothing records that a module's base.js replaces a reference call with a different algorithm. The JS comment is the only record, and the routines' tests check properties, which both algorithms satisfy.

## Evidence

- `lib/lapack/base/dstevr/lib/base.js` (comment at the eigenvector path); dsyevr and zheevr the same. `grep -c stemr` finds nothing in their base.js, and no `lib/lapack/base/[dz]stemr` exists.
- Found while migrating dstevr to ilaenv (ticket 0049).

## Reproduce

```bash
grep -l "CALL [DZ]STEMR" data/lapack-3.12.0/SRC/[dz]*.f; ls -d lib/lapack/base/[dz]stemr
```

## Resolution

DSTEMR and ZSTEMR are translated (lib/lapack/dstemr, lib/lapack/zstemr), with the MRRR helpers they need: DLARRE, DLARRV and ZLARRV. Each matches its Fortran fixtures bit for bit (dstemr 75 cases, zstemr 79, including clustered and glued spectra and an INFO = 22 failure).

dstevr, dsyevr and zheevr now follow the reference's block: with vectors and all eigenvalues wanted (RANGE 'all', or 'index' with IL = 1 and IU = N) and IEEEOK = 1 they call dstemr/zstemr (TRYRAC = ABSTOL <= 2*N*EPS), fall back to dstebz + dstein/zstein when it fails, and fill ISUPPZ (0-based). dsyevr's WORK partitions now include the reference's INDDD, so dsytrd and dormtr see the reference's workspace lengths. Their MRRR-path fixture cases (w, Z without sign normalization, ISUPPZ) match bit for bit; zheevr's N = 12 cases match bit for bit in exact mode only, because of dznrm2's summation order (ticket 0133).

Found along the way and fixed in the same PR: dlasq5 took TAU by value where the reference updates it (dlasq2 and its callers could differ in the last bits); the N = 1 paths of the three drivers set Z(1,1) (and ISUPPZ) only when M = 1, where the reference does whenever vectors are wanted. Ticket 0172 records V8's Math.log differing from libm in the last bit (dlarre's RTOL).
