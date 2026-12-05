---
id: 0142
title: Complex modulus written as sqrt(re*re + im*im) underflows and overflows where the reference's ABS or DLAPY2 does not
status: resolved
area: base
opened: 2026-12-04
resolved: 2026-12-05
---

## Problem

Fortran's `ABS` of a COMPLEX, and LAPACK's `DLAPY2`, compute a modulus that is scaled against underflow and overflow (gfortran's `ABS(Z)` calls `cabs`, which is `hypot`). Several JS translations compute it as `Math.sqrt( re * re + im * im )` instead. That form returns 0 when both parts are below about 1e-154, and Infinity when either is above about 1e154. A routine that then divides by the modulus produces Infinity or NaN, often with info = 0. Ticket 0026 was one case: zlahqr's `RTEMP = ABS( TEMP )` underflowed and zgees returned NaN for any input of norm below 1e-139 (fixed there, with zlaqr0/zlaqr4; see test/harness/LEARNINGS.md 2026-12-04).

Not every `sqrt( x*x + y*y )` is wrong. Where the reference itself writes `SQRT( A*A + B*B )` (common in the real d-routines: dlaic1, dlasd5, dlaed5, dlasv2), the JS is faithful and must stay. Each site has to be checked against the line of reference it translates.

## Evidence

The pattern, `Math.sqrt( x * x + y * y )` and parenthesised variants in `lib/**/base.js`, by module (after the 0026 fix): zlaic1 (9), dlaic1 (7), zlansy (6), zlansp (6), dlasd5 (6), ztgex2 (4), zlanhp (4), zlanhe (4), dlaed5 (4), dlartgp (3), zptcon (2), zlags2 (2), zlaesy (2), zhgeqz (2), zhbtrd (2), zgebal (2), dlasv2 (2), dlartg (2), and one each in zunbdb1–4, zptrfs, zlansf, zlanhf, zlaev2, zgsvj1, zggbal, zgetrf2, dorbdb1–4, dlas2, dhgeqz. Also check the local helpers named `cabs` in zlansf, zlaesy, zggbal and zlanhf, and the `abssq` in zlartg.

Most likely to matter: those on eigenvalue/QZ paths that are reached through a driver's SMLNUM/BIGNUM scaling (zhgeqz, ztgex2, zgebal, zggbal), and the norms (zlansy/zlanhe/zlansp/zlanhp/zlansf/zlanhf), which return 0 or Infinity for matrices whose norm is representable.

## Reproduce

```bash
grep -rnP "Math\.sqrt\(\s*\(?\s*(\S+?)\s*\*\s*\1\s*\)?\s*\+" lib --include=base.js
```

A lint rule that flags this pattern in z-routines (with an allow-comment citing the reference line for faithful sites) would stop new cases.

## Resolution

Every complex-modulus site was checked against the reference line it translates (LAPACK 3.12.0; none of these lines changes in 3.12.1). The translations of complex `ABS` and `DLAPY2` now use `hypot` from `lib/util.js`. It is bit-identical to the naive form wherever squaring is safe, exactly scale-equivariant outside that range, and costs about as much as the naive form; stdlib's `hypot` costs about 12× as much (LEARNINGS.md 2026-12-05). The sites: 45 sites in zgsvj1, zptrfs, zgebal, zggbal, zlaev2, zptcon, zlags2, zlaesy, zhbtrd, zgetrf2, ztgex2, zhgeqz, zlansy, zlanhe, zlansp, zlanhp, zlansf and zlanhf, and 6 in zhetf2, zhetf2_rk and zhetf2_rook. zlahqr, zlaqr0 and zlaqr4 (ticket 0026) moved from stdlib's `hypot` to it as well. Faithful real `SQRT( A*A+B*B )` sites stay as they are (listed in LEARNINGS.md, 2026-12-05). Each module has a scale-equivariance regression test at 2^±600 named `… (ticket 0142)` in `test/test.strided.js`, and every one fails on the old code except zgsvj1's, whose site was provably harmless. That test also found and fixed zhetf2_rk's rank-2 update, which multiplied before dividing by D where the reference divides first. A new lint rule, `no-naive-complex-modulus` (`lint/rules/`, enabled in `eslint.config.cjs`), rejects `Math.sqrt( re*re + im*im )` whenever the operands are the two parts of one complex value; the corpus is clean. Complex division through a squared denominator is ticket 0143.
