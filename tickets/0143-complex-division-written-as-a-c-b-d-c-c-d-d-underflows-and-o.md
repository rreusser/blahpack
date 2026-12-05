---
id: 0143
title: Complex division written as (a*c + b*d) / (c*c + d*d) underflows and overflows where gfortran's division does not
status: open
area: base
opened: 2026-12-05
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
