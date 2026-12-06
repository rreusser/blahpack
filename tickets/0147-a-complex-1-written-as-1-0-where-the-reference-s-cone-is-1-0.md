---
id: 0147
title: A complex -1 written as (-1, +0) where the reference's -CONE is (-1, -0) can flip the sign of zero results
status: resolved
area: base
opened: 2026-12-06
resolved: 2026-12-06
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

## Resolution

Fixed in 06084ea887. Every new Complex128( -1, 0 ) in the 78 modules was checked against the reference argument it translates: 70 are -CONE or -ONE of a COMPLEX*16 (1, 0) and are now new Complex128( -1.0, -0.0 ) with a comment saying so; 8 stay (-1, +0) because the reference writes an explicit (-1, 0) or DCMPLX(-1) or a real -1 (ztgsyl, zunbdb2, zunbdb6, zlarft, zla_gbrfsx_extended, zla_gerfsx_extended, zla_herfsx_extended, zla_porfsx_extended). Signed-zero regression tests against new Fortran cases in zgetf2, zgetrf2, zgbtf2, zgetc2, zlaqps, zunhr_col, zlasyf, zlasyf_rook, zlahef, zlahef_rk, zlahef_rook and zpotf2, each failing on (-1, +0). Nothing yet stops a new (-1, +0) written for -CONE.
