---
id: 0165
title: Expert drivers skip the reference's check that user-supplied scale factors are positive
status: resolved
area: base
opened: 2026-12-09
resolved: 2026-12-09
---

## Problem

With `FACT = 'F'` and the matrix already equilibrated (`EQUED` set), the reference expert drivers check the scale factors the caller supplies and return a negative INFO if any is not positive (for example zppsvx: `IF( SMIN.LE.ZERO ) INFO = -8`; dgesvx/dgbsvx check R and C the same way). None of the JS translations does: they go on and compute SCOND (or ROWCND/COLCND) from the zero or negative factors and solve with them, where the reference rejects the call. (Until branch nan-minmax-0058c, dgesvx, zgesvx and zgbsvx did not compute ROWCND/COLCND at all with `FACT = 'F'`, and returned FERR as NaN; they now do, as dgbsvx did.)

## Evidence

- Found 2026-12-09 during the ticket 0058 sweep (zppsvx, zppsvx.f:392). A grep over the reference shows the same check in all 10 translated expert drivers: dgbsvx, dgesvx, dpbsvx, dposvx, dppsvx, zgbsvx, zgesvx, zpbsvx, zposvx, zppsvx. None of their `base.js`, `strided.js` or wrapper files has a corresponding check (no `<= 0` test on S, R or C, no INFO -8..-12 path).
- Not checked yet: how stdlib-style argument validation should report this (the wrappers throw for invalid arguments; this INFO depends on array contents, which wrappers normally don't inspect).

## Reproduce

```bash
grep -n "SMIN.LE.ZERO\|RCMIN.LE.ZERO" data/lapack-3.12.1/SRC/*svx.f
grep -lE "smin <= 0|rcmin <= 0" lib/lapack/*svx/lib/*.js
```

## Resolution

Branch svx-checks-0165. With FACT = 'F' and EQUED set, all 10 expert drivers (dgesvx, zgesvx: R -11, C -12; dgbsvx, zgbsvx: R -13, C -14; dposvx, zposvx: S -10; dpbsvx, zpbsvx: S -11; dppsvx, zppsvx: S -8) now return the reference's negative INFO in base.js before writing anything, when a supplied scale factor is zero or negative (NaN entries ignored, as gfortran's MIN does). The wrappers pass INFO through rather than throwing, since the condition depends on array contents (as dgecon's INFO = -5 does); the @returns docs say so. Reference fixtures bad_scale_* in each module record the INFO and that X, FERR, BERR, RCOND and EQUED are untouched; test/run_fortran.sh now links a test program's own no-op XERBLA in place of the reference one (which STOPs), so negative-INFO cases can be recorded.
