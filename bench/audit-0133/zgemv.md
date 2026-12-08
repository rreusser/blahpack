# zgemv — ticket 0133 audit

Scratch dir: `bench/audit-0133/zgemv/` (shared harness in `../dgemv/`).

## Reference order

`data/lapack-3.12.1/BLAS/SRC/zgemv.f`. The unit-increment and general branches have identical arithmetic. Complex products are `(a+bi)(c+di) = (ac − bd) + (ad + bc)i` with no FMA (`-O2 -ffp-contract=off -march=armv8-a`; Homebrew's default -mcpu=apple-m1 would emit FCMLA). Complex addition is componentwise.

- **Quick return**: M = 0, N = 0, or (ALPHA = 0 and BETA = 1). **BETA** ≠ 1: Y = 0 if BETA = 0, else Y = BETA*Y. ALPHA = 0 then returns.
- **TRANS = 'N' (axpy)**: TEMP = ALPHA*X(J) for J = 1..N; for I: Y(I) = Y(I) + TEMP*A(I,J). Per element: `y_i = ((y_i + t_1*a_i1) + t_2*a_i2) + ...`.
- **TRANS = 'T' (dot)**: TEMP = 0; TEMP = TEMP + A(I,J)*X(I) for I = 1..M; Y(J) = Y(J) + ALPHA*TEMP.
- **TRANS = 'C' (dot)**: the same with DCONJG(A(I,J))*X(I) = `(ar*xr + ai*xi, ar*xi − ai*xr)`. This is bit-equal to the product with `(ar, −ai)`, since negation is exact.

## Where the shipped kernel departs

`lib/blas/zgemv/lib/base.js` picks the form by **storage** (line 135: `|sb2| <= |sb1|` → dot form), not by `trans`. Within each form the arithmetic is already in reference order. Unlike dgemv, the axpy form adds each column's term into `yr`/`yi` one at a time (281–294).

| branch / layout | shipped form | verdict |
|---|---|---|
| N, col-major | axpy, 4 columns/pass (250–361) | **identical** |
| N, row-major | dot form (136–248) | **departs**: sums from 0 and applies alpha at the end (207–214, 245–246), where the reference applies alpha per term and accumulates in y. Fails even for N = 1. |
| T / C, col-major | dot form | **identical** |
| T / C, row-major | axpy form | **departs**: alpha per term into y, where the reference sums from 0 and applies alpha once. Fails even for M = N = 1. |
| beta / quick returns | 69–133 | identical |

Against gfortran (1296 cases × 5 layouts): `current` is bit-identical in 432/432 cases for every op on col, gen and negcol layouts, and in only 117/432 (N), 125/432 (T) and 129/432 (C) on row-major layouts.

## Oracle

`bench/zgemv-opt/variants/v0-reference.js` is **bit-identical to gfortran on every branch** (N, T and C: 432/432 each, all 5 layouts).

## Prototype

`bench/audit-0133/zgemv/proto.js` is base.js with a new form selection and two new branches:

1. N, col-major: base.js's axpy form, unchanged.
2. N, row-major: a "dot form seeded with y": `acc_r = y[i+r]`, then `acc_r += t_j * B[i+r,j]` over j, four rows per pass. For leny ≥ 16 the products `t_j = alpha*x_j` are precomputed once into a per-call `Float64Array(2*lenx)` (exact: the same value as the reference's TEMP). Below that they are recomputed per 4-row pass. Recomputing everywhere cost about 6% (1.06 at n = 512 and 2048). The precompute removes it.
3. T / C, col-major: base.js's dot form, unchanged.
4. T / C, row-major: for `lenx*leny < 4096`, the dot form walks the large stride in 4-output strips. Above that, the reference's TEMPs accumulate in a per-call `Float64Array(2*leny)`, walking A's unit-stride rows 4 at a time, each product added to the accumulator separately. Then `y += alpha*w`.

**Bit-identity vs gfortran: 0 mismatching bits.** The matrix is 1296 cases: N ∈ 0..33 ∪ {64, 129}, each with 3 M values (M = N plus 2 random, so M ≠ N is common), × {N, T, C} × incx/incy ∈ {(1,1), (−1,2), (3,−2)} × random complex alpha/beta from {0, 1, −1, 0.5, i, random}, plus a 6×6 alpha×beta grid on 5×7, 7×5 and 33×17. Data has mixed magnitudes, zeros and cancellation. Each case runs on 5 layouts with NaN padding: 6480 runs, all bit-identical. This holds with the scratch path forced on (`TRANS_SCRATCH=1`), forced off (`=0`), and on the default threshold, and with `PRE_MIN` = 1 / default / ∞.

## Indicative timing

Interleaved processes, median of 5; µs per call. Square n×n, alpha = (0.7, 0.2), beta = (0.3, −0.1).

| op/layout | n | ref | current | proto | proto/cur | cur/ref |
|---|---|---|---|---|---|---|
| N/col | 8 | 0.1948 | 0.1587 | 0.1563 | 0.985 | 0.815 |
| N/col | 64 | 6.723 | 4.543 | 4.533 | 0.998 | 0.676 |
| N/col | 512 | 417.4 | 278.9 | 279.5 | 1.002 | 0.668 |
| N/col | 2048 | 6663 | 4553 | 4543 | 0.998 | 0.683 |
| N/row | 8 | 0.1974 | 0.1639 | 0.1673 | 1.021 | 0.830 |
| N/row | 64 | 6.763 | 4.415 | 4.604 | 1.043 | 0.653 |
| N/row | 512 | 469.0 | 273.1 | 272.1 | 0.996 | 0.582 |
| N/row | 2048 | 3.736e+4 | 4519 | 4462 | 0.987 | 0.121 |
| T/col | 8 | 0.1975 | 0.1597 | 0.1621 | 1.015 | 0.809 |
| T/col | 64 | 6.777 | 4.380 | 4.407 | 1.006 | 0.646 |
| T/col | 512 | 420.4 | 267.2 | 270.8 | 1.013 | 0.636 |
| T/col | 2048 | 6761 | 4477 | 4432 | 0.990 | 0.662 |
| T/row | 8 | 0.1978 | 0.1626 | 0.1627 | 1.001 | 0.822 |
| T/row | 64 | 6.770 | 4.620 | 4.745 | 1.027 | 0.682 |
| T/row | 512 | 438.2 | 286.0 | 278.0 | 0.972 | 0.653 |
| T/row | 2048 | 3.239e+4 | 4579 | 4595 | 1.003 | 0.141 |
| C/col | 8 | 0.1978 | 0.1537 | 0.1586 | 1.032 | 0.777 |
| C/col | 64 | 6.839 | 4.346 | 4.351 | 1.001 | 0.635 |
| C/col | 512 | 425.8 | 270.5 | 269.4 | 0.996 | 0.635 |
| C/col | 2048 | 6729 | 4369 | 4353 | 0.996 | 0.649 |
| C/row | 8 | 0.1901 | 0.1532 | 0.1528 | 0.997 | 0.806 |
| C/row | 64 | 6.824 | 4.542 | 4.689 | 1.032 | 0.666 |
| C/row | 512 | 431.2 | 282.8 | 270.5 | 0.957 | 0.656 |
| C/row | 2048 | 3.365e+4 | 4538 | 4547 | 1.002 | 0.135 |

The large sizes show no cost above 2%. Every branch that runs the same code as current (N/col, T/col, C/col) reads 0.99–1.01 at 512 and 2048, which is the noise floor. The 1.03–1.04 at n = 64 on row-major comes from the per-call scratch allocation (the scratch thresholds sit at 4096 elements and leny = 16, so n = 64 just crosses them) and a second code path. Raising the thresholds to about 16384 elements would likely remove it, since the strip / recompute path costs nothing at that size.

Bench: `node bench/audit-0133/zgemv/bench.mjs <current|proto|ref> <n> [no-transpose|transpose|conjugate-transpose] [col|row]`; `bench-all.mjs` interleaves (env `CONFIGS`, `SIZES`). Raw output: `final-bench.txt`.

## Recommendation

**Convert.** Col-major is already exact. Row-major needs the two branches above, about 200 lines (mostly the unrolled complex loops). The same scratch caveat as dgemv applies. About half a day including `reference_order` row-major fixture cases for N, T and C, and a zero-tolerance bench/zgemv-opt/check.mjs.

## Impact

- 42 LAPACK base.js import zgemv directly; 149 reach it transitively.
- Modules whose tests cite 0133 and reach zgemv: 28 (zgebrd, zgelqf, zgeqrf, zgeqrt2, zgerfs, zgesvx, zgges, zggrqf, zhetrd, zhetrd_he2hb, zhetrf, zhpevx, zhpsvx, zla_gerfsx_extended, zlahef, zlahef_rk, zlaqps, zlaqr2, zlaqr3, zlasyf_rk, zpbsvx, zpbtrf, zsprfs, zspsvx, zsysv, zsytrf_aa, zungtr, zupgtr). zgemv is the only reordered kernel on the path of zgeqrt2, zhetrf, zhpsvx, zla_gerfsx_extended, zlahef, zlahef_rk, zlasyf_rk, zsprfs, zspsvx and zupgtr.
- **zla_gerfsx_extended**: in ticket 0133's 2026-12-05 note, `Y[0]` is one ulp off in three cases and the backward error differs by 20%. Its path reaches no other reordered kernel, so after conversion the result should either match exactly or the remaining difference will point to something else (ticket 0145 tracks the comparator).
- Tests naming zgemv's reordering: zgelq2, zgels, zgeql2, zlauu2, zpotf2, zsytrs (`lib/lapack/zsytrs/test/test.zsytrs.js:120`: "zgemv/zgeru reorder their sums on a col<->row flip (~1 ULP)", a cross-layout comparison that could become exact), zungqr, zungr2, zunmr2, and `test/harness/LEARNINGS.md:1154, 1359`. Since col-major is already exact, the visible effect of converting is **cross-layout bit-identity**. Fortran fixtures are col-major, so fixture tests on col-major inputs are unaffected by zgemv alone.
