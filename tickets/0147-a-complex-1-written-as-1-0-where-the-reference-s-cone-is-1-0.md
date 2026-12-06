---
id: 0147
title: A complex -1 written as (-1, +0) where the reference's -CONE is (-1, -0) can flip the sign of zero results
status: open
area: base
opened: 2026-12-06
---

## Problem

The reference passes `-CONE` to ZGEMV, ZGEMM, ZGEMMTR and the like. Negating the constant `(1, 0)` gives `(-1, -0)`. Many JS translations define the same argument as `new Complex128( -1.0, 0.0 )`, which is `(-1, +0)`. The two give the same value for every nonzero result, but a product with a zero imaginary part can come out `-0` where the reference has `+0` (or the reverse), and a later division or `atan2` can turn the sign of a zero into a visible difference. Where the reference writes `DCMPLX( -1.0D0, 0.0D0 )` or a PARAMETER of `(-1, 0)`, `+0` is right; each site has to be checked against the line it translates.

## Evidence

- zlasyf_rk (ticket 0110 battery, 2026-12-06): `NEGCONE = (-1, +0)` made a zero entry of the factor `-0` where the reference has `+0`, in 3 of 138 cases. Confirmed with a standalone ZGEMMTR call and an instrumented zlasyf_rk.f. Fixed there: `new Complex128( -1.0, -0.0 )`.
- `grep -rlE "new Complex128\( -1(\.0)?, 0(\.0)? \)" lib/*/*/lib/*.js` lists 78 modules, among them zgetrf, zpotrf, zhetrd, zlarfb, zlarft, zlasyf, zlahef_rk and the *rfs refinement routines. zhbgst is on the list and matches its reference battery bit for bit, signed zeros included, so not every site is reached by a zero.

## Reproduce

```bash
grep -rnE "new Complex128\( -1(\.0)?, 0(\.0)? \)" lib/*/*/lib/*.js | head
```
