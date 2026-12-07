---
id: 0149
title: Local complex square roots ignore the sign of a zero imaginary part
status: resolved
area: base
opened: 2026-12-07
resolved: 2026-12-07
---

## Problem

Fortran's `SQRT( Z )` of a COMPLEX*16 value follows the sign of a zero imaginary part: gfortran gives `SQRT( (-4D0, -0D0) ) = (0, -2)` and `SQRT( (-4D0, +0D0) ) = (0, +2)`. The JS translations compute complex square roots with local copies that return `(0, +sqrt(-re))` whenever the imaginary part is zero and the real part negative, whatever the zero's sign. A Wilkinson shift or eigenvalue computed from it then has the wrong sign for real-valued input stored as complex, so iterates and outputs can differ from the reference's. Ticket 0143 made the complex divisions produce the reference's signed zeros, so these square roots now see the same `-0` inputs gfortran's do.

As with division (ticket 0143), the fix is one central complex square root in `lib/cmplx.js`, checked bit for bit against gfortran, that allocates nothing, with the local copies replaced by calls to it.

## Evidence

- `lib/lapack/zlahqr/lib/base.js` `csqrt( -4, -0, out )` gives `[0, 2]`; gfortran gives `(0, -2)`.
- `lib/lapack/zlaesy/lib/base.js` has its own `csqrt` with the same branch.
- `lib/lapack/zlaqr0/lib/base.js` and `lib/lapack/zlaqr4/lib/base.js` inline `SQRT( -DET )` and choose the sign with `negDetI >= 0 ? w2 : -w2`, which treats -0 as positive.
- `lib/lapack/zhgeqz/lib/base.js` also has a local complex square root, not yet checked.
- Related signed-zero slip in the same family: zlahqr translates `TEMP = ONE - T1` (ONE complex) with `tempi = -t1i`; the reference computes `0 - t1i`, which is +0 where the JS gives -0.

Found by the ticket 0143 sweep (2026-12-07).

## Reproduce

```bash
node -e "import('./lib/lapack/zlahqr/lib/base.js')" # csqrt is module-private: compare a Fortran SQRT((-4d0,-0d0)) with the local copies' branch for im === 0
grep -n "csqrt\|negDetI >= 0" lib/lapack/{zlahqr,zlaesy,zlaqr0,zlaqr4,zhgeqz}/lib/base.js
```

## Resolution

Fixed in 963bb8ea57. cmplx.sqrtTo (lib/cmplx.js) is the one complex square root: macOS libm's csqrt in its operation order (fma on the real part, emulated by util.fmaSquare), C99 Annex G special values, branch chosen by the sign bit of the real part. It matches gfortran's SQRT bit for bit on 3681 cases (test/fortran/test_complex_abs_sqrt.f90), signed zeros and constructed rounding ties included. zlahqr, zlaesy and zhgeqz use it in place of their local copies, each with gfortran regression tests on a zero imaginary part of either sign. Fixing the square root exposed componentwise real*complex arithmetic in the same modules; they now use cmplx.rmulRe/rmulIm, and the remaining modules are ticket 0152. Rule blahpack/no-local-complex-sqrt rejects new local square roots. Left open: zlaqr0/zlaqr4's unreachable fallback (ticket 0151). LEARNINGS 2026-12-07.
