---
id: 0157
title: dznrm2 combines its small and medium sums as ymax*sqrt(1+r^2) where the reference computes sqrt(ymax^2*(1+r^2))
status: resolved
area: base
opened: 2026-12-08
resolved: 2026-12-08
---

## Problem

When dznrm2 has both small (below 2^-511) and medium components, its fallback combine returns `ymax*sqrt(1 + (ymin/ymax)^2)`; reference dznrm2.f90 computes `sqrt(ymax**2*(1 + (ymin/ymax)**2))` (scl = 1, sumsq = ymax**2*(...)). The two round differently, so the result differs from the reference in the last bits. The preserved oracle `bench/dznrm2-opt/variants/v0-reference.js` has the same slip, so the bench gate could not catch it, and no fixture has comparable small and medium components.

## Evidence

- `lib/blas/dznrm2/lib/base.js` lines 158-178 (the fallback combine); dnrm2 uses the reference form.
- Ticket 0133 audit (2026-12-07, `bench/audit-0133/dznrm2.md`): against gfortran, 74 of 185 cases with comparable small and medium components (about 1e-155 against 3e-154) differ; v0 differs in 75 of 2405 cases overall.
- Fix: the reference combine in base.js and in v0-reference.js, with a Fortran fixture case holding one component near 1e-155 and one near 3e-154.

## Reproduce

```bash
# The shipped combine (ymax*sqrt(1+r^2)) against the reference (sqrt(ymax**2*(1+r**2))):
grep -n "Math.sqrt( 1.0 +" lib/blas/dznrm2/lib/base.js
grep -n "sumsq = ymax\*\*2" data/lapack-3.12.1/BLAS/SRC/dznrm2.f90
```

## Resolution

Fixed in f67457bcd3: base.js and the bench oracle use the reference combine sqrt(ymax**2*(1+r**2)); fixtures smallmed_* pin it bit for bit.
