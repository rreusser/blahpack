---
id: 0143
title: Complex division written as (a*c + b*d) / (c*c + d*d) underflows and overflows where gfortran's division does not
status: resolved
area: base
opened: 2026-12-05
resolved: 2026-12-07
---

## Problem

A Fortran complex division `X / Y` is computed by gfortran with a scaled algorithm (Smith's method, or libgcc's `__divdc3`), which neither underflows nor overflows when the operands are representable. Some JS translations divide by forming the squared modulus of the divisor, `den = c*c + d*d`, then `( a*c + b*d ) / den`. When both parts of the divisor are below about 1e-154, `den` underflows to 0 and the quotient is Infinity or NaN. When either part is above about 1e154, `den` overflows and the quotient is 0. The reference gets the right answer in both cases.

This is the companion to ticket 0142, which covers the complex modulus `ABS(Z)`. It is a separate ticket because the fix is different: a scaled division such as `cdivAt` in `lib/cmplx.js` (Smith's formula), not `hypot`.

## Evidence

Found while triaging ticket 0142. These sites form `den`/`rtemp` as a squared modulus and divide by it:

- `lib/lapack/zgttrf/lib/base.js`: `den = ar * ar + ai * ai` for `FACT = DL(I) / D(I)` and the pivoted variant (4 sites).
- `lib/lapack/zgtts2/lib/base.js`: `den = dv[ id ] * dv[ id ] + dv[ id + 1 ] * dv[ id + 1 ]` for `B(I,J) / D(I)` (9 sites).
- `lib/lapack/zlatdf/lib/base.js:234`: `rtemp = dR*dR + dI*dI` for `TEMP = ONE / Z(I,I)`.

So a complex tridiagonal system whose entries are all below about 1e-154 is factored and solved into Infinity/NaN by zgttrf/zgtts2 (and the zgtsv/zgtsvx drivers above them). The pattern search was by regex on assignments named `den`/`rtemp`/`denom`, so it can miss sites that use other names; a lint rule (like `no-naive-complex-modulus`) would find them reliably.

## Reproduce

```bash
grep -rnP "(den|rtemp|denom)\s*=\s*\(?\s*(\w+(?:\[[^\]]+\])?)\s*\*\s*\2\s*\)?\s*\+" lib --include=base.js
```

## Resolution

Fixed in 0d1fdcc43c. cmplx.divTo / divAt (lib/cmplx.js) are the one complex division: gfortran's Smith in its operation order, complex/real as division by (d, +0), checked bit for bit on 3000 gfortran cases (test/fortran/test_complex_division.f90), allocation-free and as fast as an inline copy (bench/bench-complex-division.mjs). A scan of the reference's COMPLEX*16 declarations found every division in the translated z-routines; all go through divTo/divAt, ZLADIV/DLADIV sites through their modules. Each changed module has gfortran regression tests that fail on the old code (extreme magnitudes for the sum-of-squares sites, signed zeros elsewhere). Rule blahpack/no-naive-complex-division rejects new sum-of-squares, reciprocal, local-Smith and allocating divisions. Left open elsewhere: zlaqr0/zlaqr4's untestable fallback (ticket 0151), complex square roots (0149), util.hypot vs libm (0150). LEARNINGS 2026-12-07.
