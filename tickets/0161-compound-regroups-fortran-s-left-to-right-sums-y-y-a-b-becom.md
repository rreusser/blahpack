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

### 2026-12-08: corpus audit (branch `audit-0161`)

Every Fortran statement of the shape `X = X ± A ± B` in the 907 translated
sources (313, the same list the perl command below prints) was checked
against its JS: 67 are floating point, in 31 routines beyond those above.
Misgrouped and fixed, each with a new or tightened exact Fortran-fixture
test that the old code fails:

- `zsyr2k` (both `trans` branches), `dsptrf`, `dlaein`. `dggbal`,
  `zggbal` (`WORK = WORK - TA - TB`): internal only; no output difference
  over 200,000 random pencils.
- Already left to right: `dasum`, `ddot`, `dsymv`, `zhemv`, `zsymv`,
  `dsyr2k`, `zher2k`, the `*sytf2*`/`*hetf2*` family, `zhptrf`, `dlaln2`,
  `dlaqtr`, `dlasq2`, `dtgevc`, `ztgevc`, `ztgsy2`, `dlarrd`, `dstebz`,
  `dsbgst`, `zhbgst`.

The audit turned up two more shapes of the same bug (evaluation order that
differs from gfortran's), found by widening the search:

1. **A complex product split inside a longer sum.** Fortran
   `C = BETA*C + TEMP1*A + ALPHA*TEMP2` forms each product's real part whole
   (`bR*cR - bI*cI`) before adding; JS `bR*cR - bI*cI + t1R*aR - t1I*aI + tR`
   does not. Fixed in `zsymm` (3 updates) and `zsyrk` (`ALPHA*TEMP +
   BETA*C`). Search: an AST scan of `lib/*/z*/lib/*.js` for `+`/`-` chains
   whose product pairs start after the first term (34 hits; the rest are
   real-valued sums in Fortran order). Shipped complex level-3 kernels
   otherwise clean; several non-reference bench variants (`bench/zher2k-opt`,
   `ztrmm-opt`, `zgemm-opt`, `zhemm-opt` v1+) still use the split shape:
   not shipped, not compared bit for bit.
2. **Fortran `**`.** gfortran expands `X**2` to `X*X` and `**` binds
   tighter than `*`: `A*X**2` is `A*(X*X)`, which JS `a*x*x` is not. Fixed
   in `dlaed2`, `dspgst`, `dsygs2`, `zhegs2`, `zhpgst`, `zlanhe`, `zlanhf`;
   also `dggbal`/`zggbal` (`COEF5*(EW-EWC)**2`) and `dstebz`
   (`*ULP**2`), where no output can change. An integer *variable* exponent
   (`SCLFAC**IR`) is libgcc's `__powidf2` (repeated squaring), not a
   correctly rounded pow: `dggbal`/`zggbal` now use `util.powi`, which
   matches gfortran for every exponent in [-330, 310] where `Math.pow( 10, n )`
   differs for 520 of those 641. The other `Math.pow` uses are powers of 2,
   `x**2`, or real exponents that match libm (checked: `EPS**(-1/8)`,
   `EPS**(2/3)`).

Still open: the guard. A JS lint rule cannot tell a misgrouped real sum
(`y += a*x + b*z`) from a correct complex product (`yr += ar*xr - ai*xi`);
the shapes are the same. Candidates: a check over the Fortran that lists
these statement shapes per translated routine and fails on any not recorded
as reviewed, or relying on exact fixture tests (now in place for every fixed
site). Undecided.

## Reproduce

```bash
# Lists candidate `X = X + A + B` statements (pass any routine's source); check each JS site.
perl -ne 'print "$ARGV:$.: $_" if /^\s+([A-Z][A-Z0-9_]*(?:\([^=]*\))?)\s*=\s*\1\s*[-+][^-+]*[-+]/; close ARGV if eof' data/lapack-3.12.1/BLAS/SRC/dspmv.f data/lapack-3.12.1/SRC/dpbrfs.f
```

## Done when

Every floating-point `X = X ± A ± B` in a translated routine is evaluated left to
right in its JS, and a check (lint rule or a script over the Fortran cache)
keeps it so.
