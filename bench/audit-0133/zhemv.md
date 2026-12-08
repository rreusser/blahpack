# zhemv — ticket 0133 audit

Scratch dir: `bench/audit-0133/zhemv/` (shared harness in `../dgemv/`).

## Reference order

`data/lapack-3.12.1/BLAS/SRC/zhemv.f`. The unit-increment and general branches have identical arithmetic. Complex products follow gfortran's rules: `(a+bi)(c+di) = (ac − bd) + (ad + bc)i`, no FMA (`-ffp-contract=off -march=armv8-a`), and complex addition is componentwise.

- **Quick return**: N = 0 or (ALPHA = 0 and BETA = 1). **BETA** ≠ 1: Y = 0 if BETA = 0, else Y = BETA*Y (full complex product). ALPHA = 0 then returns.
- **UPLO = 'U'**: for J: TEMP1 = ALPHA*X(J), TEMP2 = 0. For I < J: Y(I) = Y(I) + TEMP1*A(I,J) and TEMP2 = TEMP2 + DCONJG(A(I,J))*X(I). Then `Y(J) = Y(J) + TEMP1*DBLE(A(J,J)) + ALPHA*TEMP2`, evaluated as `(Y + TEMP1*d) + ALPHA*TEMP2`. TEMP1*DBLE is COMPLEX×REAL: gfortran promotes it to `(d, +0)` (CONVENTIONS C6, `lib/mixed.js` / `lib/mixed-exact.js`). The diagonal's imaginary part is never read.
- **UPLO = 'L'**: for J: TEMP1 = ALPHA*X(J), TEMP2 = 0, Y(J) = Y(J) + TEMP1*DBLE(A(J,J)). For I > J: the same axpy and conjugated dot. Then Y(J) = Y(J) + ALPHA*TEMP2.
- Per element (upper): `y_i = (((y_i + t_i*d_i) + alpha*s_i) + t_{i+1}*a_{i,i+1}) + ...` with `s_i = sum_{k<i} conj(a_ki)*x_k` from 0. Lower is the mirror image (see dsymv.md).

## Where the shipped kernel departs

`lib/blas/zhemv/lib/base.js` does **not** normalize by symmetry. It runs the column kernels for the given `uplo` on any layout, 4 columns per pass. The only departures are groupings:

- **Upper**: lines 163–164 compute `yr += (p0) + (p1) + (p2) + (p3)` over the rectangular rows, i.e. `y + ((p0+p1)+p2)+p3` instead of `(((y+p0)+p1)+p2)+p3`. Lines 185–186, 198–199, 219–220, 248–249 and the remainder at 275–276 compute `y += rmul(d, t) + alpha*s`, grouped, where the reference has `(y + t*d) + alpha*s`. The corner's s updates are already sequential, and correct.
- **Lower**: lines 393–394 (the same grouped 4-term y update). The diagonal (304, 334, 356, 370), the corner, the final `y += alpha*s` and the remainder are identical.
- beta, quick returns, conj product `(ar*xr + ai*xi, ar*xi − ai*xr)` (bit-equal to the product with `(ar, −ai)`): identical.

Against gfortran (792 cases × 5 layouts, exact mode): `current` is bit-identical in 120/396 upper cases and 148/396 lower cases, the same on every layout because there is no layout switch.

## Oracle

**`bench/zhemv-opt/variants/v0-reference.js` is NOT bit-identical to gfortran for UPLO = 'U'**: 185/396 match, on every layout, and the first failure is N = 2. Line 108 computes `yv[jy] += (temp1R*ajjR) + ((alphaR*temp2R) − (alphaI*temp2I))`, grouping the diagonal term with the alpha*TEMP2 term; line 109 is the same for the imaginary part. The reference adds them to Y one at a time. **UPLO = 'L' is bit-identical** (396/396). v0 also uses the componentwise `temp1R*ajjR` rather than `mixed`, which is value-identical (C6) but not exact-mode exact for signed zeros. The fix is two lines.

## Prototype

`bench/audit-0133/zhemv/proto.js` is base.js with **only the 14 grouped lines rewritten left to right**: `yr = yr + (p0) + (p1) + (p2) + (p3)` and `yv[k] = yv[k] + mixed.rmulRe(...) + (alpha*s)`. There are no structural changes.

**Bit-identity vs gfortran: 0 mismatching bits** in exact mode (`node --import bin/exact-mode.mjs`), and also in the default componentwise-`mixed` mode on this data. The matrix is 792 cases: N ∈ 0..33 ∪ {64, 129}, 3 random instances each, × {U, L} × incx/incy ∈ {(1,1), (−1,2), (3,−2)} × random complex alpha/beta from {0, 1, −1, 0.5, i, random}, plus a 6×6 alpha×beta grid at N = 7 and 9. Data has mixed magnitudes, zeros, cancellation, a nonzero garbage imaginary part on the diagonal, and NaN in the unreferenced triangle. Each case runs on 5 layouts with NaN padding: 3960 runs, all bit-identical.

## Indicative timing

Interleaved processes, median of 5; µs per call. n×n Hermitian with full storage, alpha = (0.7, 0.2), beta = (0.3, −0.1).

| uplo/layout | n | ref | current | proto | proto/cur | cur/ref |
|---|---|---|---|---|---|---|
| U/col | 8 | 0.1724 | 0.1530 | 0.1513 | 0.989 | 0.887 |
| U/col | 64 | 5.256 | 3.651 | 3.680 | 1.008 | 0.695 |
| U/col | 512 | 318.4 | 220.2 | 222.2 | 1.009 | 0.692 |
| U/col | 2048 | 5183 | 3802 | 3855 | 1.014 | 0.734 |
| U/row | 8 | 0.1741 | 0.1539 | 0.1530 | 0.994 | 0.884 |
| U/row | 64 | 5.301 | 3.682 | 3.700 | 1.005 | 0.695 |
| U/row | 512 | 322.4 | 223.4 | 226.6 | 1.014 | 0.693 |
| U/row | 2048 | 15880 | 13220 | 12930 | 0.978 | 0.832 |
| L/col | 8 | 0.1767 | 0.1567 | 0.1556 | 0.993 | 0.887 |
| L/col | 64 | 5.111 | 3.604 | 3.639 | 1.010 | 0.705 |
| L/col | 512 | 314.5 | 220.0 | 222.1 | 1.010 | 0.700 |
| L/col | 2048 | 5042 | 3766 | 3830 | 1.017 | 0.747 |
| L/row | 8 | 0.1762 | 0.1545 | 0.1571 | 1.017 | 0.877 |
| L/row | 64 | 5.241 | 3.695 | 3.724 | 1.008 | 0.705 |
| L/row | 512 | 317.1 | 222.2 | 224.0 | 1.008 | 0.701 |
| L/row | 2048 | 15220 | 12420 | 12780 | 1.029 | 0.816 |

Large-size cost is about +1 to 1.7% on col-major. That is under 2% but consistent across uplo and sizes, so it is probably real. The cause is the serial dependency the reference order puts into the rectangular loop: four dependent adds into yr/yi, against three adds independent of y plus one into y. That is inherent to the reference order. L/row 2048 at 1.029 sits next to U/row at 0.978 in the same run, so read it as noise at that size (memory-bound, strided).

Separately, both current and proto are 3.4x slower on row-major than col-major at n = 2048 (13 ms against 3.8 ms), because neither adapts to layout. The row-walk kernels prototyped for dsymv (`../dsymv/proto.js` `rowUpper` and `rowLower`, exact, with O(N) scratch) port directly and would fix that. That would be an improvement over current, not a cost of converting.

Bench: `node bench/audit-0133/zhemv/bench.mjs <current|proto|ref> <n> [upper|lower] [col|row]`; `bench-all.mjs` interleaves.

## Recommendation

**Convert.** It is a 14-line association fix with no structural change. Also fix v0-reference.js lines 108–109 so the gate (bench/zhemv-opt/check.mjs) can run at zero tolerance in exact mode. About 2 hours including a `reference_order` fixture case per uplo. Optional follow-up: port dsymv's row-walk kernels for row-major speed (about 0.5 day).

## Impact

- 9 LAPACK base.js import zhemv directly; 18 reach it transitively.
- Tests citing 0133 that reach zhemv: zhetrd, zhetri2, zla_porfsx_extended, zporfs, zposvx. **zla_porfsx_extended** and **zporfs** reach no other reordered kernel. Ticket 0133's 2026-12-05 note: zla_porfsx_extended's `y[1]` is −0.18749999999999994 against −0.1875, and the backward error differs by 20%, "fits the reordered zhemv ... but was not bisected". Ticket 0145 tracks its comparator. Both tests could compare exactly (or truly relative) after conversion.
- Tests naming zhemv's reordering: `lib/lapack/zhetri/test/test.validate.js`.
