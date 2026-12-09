---
id: 0161
title: Compound += regroups Fortran's left-to-right sums (Y = Y + A + B becomes Y + (A + B))
status: open
area: general
opened: 2026-12-08
---

## Problem

Fortran evaluates `Y = Y + A + B` left to right, as `(Y + A) + B`. Several
translations write it as `y += a + b`, which is `Y + (A + B)`: a different
rounding, so results differ from the reference in the last bits (and the
relative error bounds FERR/BERR built from them by up to tens of percent).
No check catches it: fixture tests compared these routines at a tolerance
blamed on reordered BLAS kernels (ticket 0133), which hid it.

## Evidence

Found while tightening the 0133 tests (branch `tighten-0133`): the exact
comparisons in dpbrfs, dpprfs, zppsvx, dspsvx, zspsvx and zpbsvx failed in both
modes; regenerating the fixtures reproduced them bit for bit, and with only
these lines regrouped every comparison matched.

Fixed on `tighten-0133`:
- BLAS: `dsbmv`, `dspmv`, `zhbmv`, `zhpmv` (upper diagonal update
  `Y(J) = Y(J) + TEMP1*A(J,J) + ALPHA*TEMP2`), `zspmv` (same); `dsyr2`,
  `dspr2`, `zher2`, `zhpr2` (`A(I,J) = A(I,J) + X(I)*TEMP1 + Y(I)*TEMP2`;
  zhpr2's diagonal also had the opposite grouping from
  `DBLE(AP) + DBLE(X*TEMP1 + Y*TEMP2)`), with their bench variants.
- LAPACK refinement: `dporfs`, `zporfs`, `dpbrfs`, `zpbrfs`, `dpprfs`,
  `zpprfs`, `dsprfs`, `zsprfs`, `dsyrfs`, `zsyrfs`, `zherfs`, `zhprfs` (upper: `WORK(K) = WORK(K) + ABS(A(K,K))*XK + S`).
- `dlagtm`, `zlagtm` (`B(I,J) = B(I,J) ± DL*X ± D*X ± DU*X`; zlagtm summed
  the products in a temporary first), `zpttrf` (`D(I+1) = D(I+1) - F*EIR - G*EII`), `zsytf2` and `zsptrf`
  (`A(I,J) = A(I,J) - A(I,K)*WK - A(I,K+1)*WKP1`), `zhetri_3x`
  (`WORK = INVD(K,K)*U + INVD(K,K+1)*V`: the complex product added as a whole).

In the same sweep: `dzsum1`, `izmax1`, `zlacn2`, `zlacon` computed Fortran's
complex `ABS` with stdlib `cabs`, which differs from gfortran's in the last bit
(ticket 0150's `util.hypot` matches it). Moved to `hypot`; lint rule
`no-naive-complex-modulus` now rejects the stdlib `cabs` import.

Still open: the rest of the corpus. Fortran statements of the shape
`X = X ± A ± B` in translated routines: 313 in 117 routines (many are integer
index arithmetic, which is exact). Each floating-point one needs its JS checked
for `+=` regrouping.

## Reproduce

```bash
# Lists candidate `X = X + A + B` statements (pass any routine's source); check each JS site.
perl -ne 'print "$ARGV:$.: $_" if /^\s+([A-Z][A-Z0-9_]*(?:\([^=]*\))?)\s*=\s*\1\s*[-+][^-+]*[-+]/; close ARGV if eof' data/lapack-3.12.1/BLAS/SRC/dspmv.f data/lapack-3.12.1/SRC/dpbrfs.f
```

## Done when

Every floating-point `X = X ± A ± B` in a translated routine is evaluated left to
right in its JS, and a check (lint rule or a script over the Fortran cache)
keeps it so.
