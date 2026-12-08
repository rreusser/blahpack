# dgemv — ticket 0133 audit

Scratch dir: `bench/audit-0133/dgemv/` (harness `common.mjs`, `harness.mjs` shared with zgemv/dsymv/zhemv).

## Reference order

`data/lapack-3.12.1/BLAS/SRC/dgemv.f` (INCX/INCY = 1 and general branches have identical arithmetic):

- **Quick return**: M = 0, N = 0, or (ALPHA = 0 and BETA = 1).
- **BETA**: BETA ≠ 1: Y(i) = 0 if BETA = 0, else Y(i) = BETA*Y(i). Then ALPHA = 0 returns.
- **TRANS = 'N' (axpy form)**: for J = 1..N: TEMP = ALPHA*X(J); for I = 1..M: Y(I) = Y(I) + TEMP*A(I,J).
  Per element: `y_i = (((y_i + t_1*a_i1) + t_2*a_i2) + ...) + t_N*a_iN`, t_j = alpha*x_j rounded once. No zero-skip in 3.12.1.
- **TRANS = 'T'/'C' (dot form)**: for J: TEMP = 0; for I = 1..M: TEMP = TEMP + A(I,J)*X(I); Y(J) = Y(J) + ALPHA*TEMP.
  Per element: `y_j = y_j + alpha*(((0 + a_1j*x_1) + a_2j*x_2) + ...)`.

## Where the shipped kernel departs

`lib/blas/dgemv/lib/base.js` picks the form by **storage** (`|sb2| <= |sb1|` → dot form, line 94), not by `trans`:

| branch / layout | shipped form | verdict |
|---|---|---|
| N, col-major (B's columns unit-stride) | axpy, 4 columns/pass | **departs**: line 153 `y[jy] += (t0*a0) + (t1*a1) + (t2*a2) + (t3*a3)` = `y + (((p0+p1)+p2)+p3)`; reference is `(((y+p0)+p1)+p2)+p3`. Remainder columns (167) identical. |
| N, row-major | dot form, 4 rows/pass (98–137) | **departs**: accumulates `s = 0 + a*x` and adds `alpha*s` at the end (120–123, 135); reference applies alpha per term (`(alpha*x_j)*a`) and accumulates in y. Even M×1 fails. |
| T, col-major | dot form | **identical** (each row's accumulator runs from 0 over j in order, `y += alpha*s`). |
| T, row-major | axpy form (139–172) | **departs**: alpha per term and y as accumulator; reference sums from 0 and applies alpha once. |
| beta / quick returns | 58, 76–92 | identical. |

Measured against gfortran (798 cases × 5 layouts): `current` is bit-identical in 145/399 N-col, 140/399 N-row, 399/399 T-col (also `gen`, `negcol`), 131/399 T-row cases.

## Oracle

`bench/dgemv-opt/variants/v0-reference.js` is **bit-identical to gfortran on every branch**: 399/399 for N and for T, on all 5 layouts (col, row, general strides, negative column strides, negative row strides). (Fortran built `-O2 -ffp-contract=off -march=armv8-a`; stream-I/O driver `driver.f90`, raw bits compared.)

## Prototype

`bench/audit-0133/dgemv/proto.js`. It keeps the 4-wide register blocking and choice of walk by storage, and changes only the arithmetic where the order breaks:

1. N, col-major: `y[jy] = y[jy] + t0*a0 + t1*a1 + t2*a2 + t3*a3`, evaluated left to right (one-line change).
2. N, row-major: a "dot form seeded with y": `acc_r = y[i+r]`, then `acc_r += (alpha*x[j]) * B[i+r,j]` over j, four rows per pass. This is the reference axpy chain walked along rows. alpha*x[j] is computed once per j per 4-row pass, with the same value as TEMP.
3. T, col-major: unchanged.
4. T, row-major: for small problems (`lenx*leny < 4096`) the dot form walks the large stride in 4-output strips. For larger ones, the reference's TEMPs accumulate in a per-call `Float64Array(leny)`, walking A's unit-stride rows 4 at a time (`w = w + a0*x0 + a1*x1 + a2*x2 + a3*x3` left to right), then `y += alpha*w`. The strided strip alone costs 4.1x at n = 2048 (9521 µs against 2335 µs), so the scratch array is needed.

**Bit-identity vs gfortran**: 0 mismatching bits. The matrix is 798 cases: N ∈ 0..33 ∪ {64, 129}, each with 3 M values (M = N plus 2 random from the same set, so M ≠ N is common), × {N, T} × incx/incy ∈ {(1,1), (−1,2), (3,−2)}, random alpha/beta from {0, 1, −1, 0.5, random}, plus a full 5×5 alpha×beta grid on 5×7, 7×5 and 33×17. Data has mixed magnitudes (2^±12), exact zeros and near-cancelling ±(1+k·2^−30). Each case runs on 5 A layouts with a leading NaN-poisoned slot and NaN in all unused A slots: 3990 runs, all bit-identical. This holds in all three scratch modes: `TRANS_SCRATCH=0` (always strip), `=1` (always scratch), and the default threshold. Run with `node check.mjs --proto`.

## Indicative timing

Interleaved processes, median of 5. Each process reports the median of 9 batches of ≥ 20 ms (µs per call). Square n×n, alpha = 0.7, beta = 0.3. Other agents were benchmarking at the same time; noise is about ±3% (T/col runs the same code in proto and current and reads 0.95–1.03).

| op/layout | n | ref | current | proto | proto/cur | cur/ref |
|---|---|---|---|---|---|---|
| N/col | 8 | 0.0715 | 0.0542 | 0.0538 | 0.993 | 0.758 |
| N/col | 64 | 2.443 | 2.092 | 2.123 | 1.015 | 0.856 |
| N/col | 512 | 261.1 | 127.9 | 127.8 | 0.999 | 0.490 |
| N/col | 2048 | 4143 | 2200 | 2190 | 0.995 | 0.531 |
| N/row | 8 | 0.0728 | 0.0528 | 0.0540 | 1.022 | 0.725 |
| N/row | 64 | 2.094 | 1.999 | 2.001 | 1.001 | 0.955 |
| N/row | 512 | 304.1 | 125.2 | 122.7 | 0.980 | 0.412 |
| N/row | 2048 | 17780 | 2209 | 2136 | 0.967 | 0.124 |
| T/col | 8 | 0.0751 | 0.0578 | 0.0555 | 0.959 | 0.770 |
| T/col | 64 | 2.699 | 2.316 | 2.188 | 0.945 | 0.858 |
| T/col | 512 | 268.3 | 123.5 | 123.2 | 0.998 | 0.460 |
| T/col | 2048 | 4136 | 2057 | 2110 | 1.026 | 0.497 |
| T/row | 8 | 0.0681 | 0.0514 | 0.0521 | 1.012 | 0.755 |
| T/row | 64 | 2.402 | 2.096 | 2.117 | 1.010 | 0.873 |
| T/row | 512 | 300.7 | 127.8 | 118.3 | 0.926 | 0.425 |
| T/row | 2048 | 15280 | 2138 | 2043 | 0.956 | 0.140 |

No large-size cost above 2% that is not noise. The one 1.026 (T/col 2048) runs code identical to current. Every shape keeps the current kernel's speed-up over the reference.

Bench script: `node bench/audit-0133/dgemv/bench.mjs <current|proto|ref> <n> [no-transpose|transpose] [col|row]` prints one number. `bench-all.mjs [rounds]` interleaves and prints the table above (env `SIZES`, `CONFIGS`, `VARIANTS`). Raw output: `final-bench.txt`.

## Recommendation

**Convert.** Every branch and layout gets the reference order at no measurable cost. Work: about 100 lines in base.js (one association fix, one new row-major no-transpose loop, a scratch path for transpose on row-major), a `reference_order` fixture case per branch, and moving DIFFERENCES.md to the bit-identical tier. bench/dgemv-opt/check.mjs can then compare at zero tolerance. About half a day. One caveat: the transpose/row-major path allocates O(N) scratch per call above 4096 elements. If kernel allocation is unwelcome, the fallback is the strided strip, which is exact but 4x slower for large row-major transposes.

## Impact

- 36 LAPACK base.js import dgemv directly; 137 LAPACK modules reach it transitively.
- Modules whose tests cite ticket 0133 and reach dgemv: 23. Of those, dlasyf_rk, dlasyf_rook, dorg2l, dspsvx, dsytrf_rk and dtrevc reach no other reordered kernel, so they could compare exactly once dgemv converts.
- Tests and DIFFERENCES that name dgemv's reordering, mostly layout-invariance fuzz deferred to backward error because "dgemv/dger ... reorder across storage order" (e.g. `lib/lapack/dgeqr2/test/test.validate.js:150`): dgbtrs, dgehd2, dgehrd, dgelq2, dgels, dgeql2, dgeqr2, dgeqrt2, dgeqrt3, dorg2l, dorg2r, dorgl2, dorgql, dorgqr, dorgr2, dorm2r, dormqr, dormr2, dormrq, dpotf2, dsytrd, dsytrf, dsytrs. Also z-routines that cite dgemv in their comments: zgbtrs, zgehd2, zgehrd, zgeqr2, zgeqrt2, zgeqrt3, zung2l, zung2r, zungl2, zungql, zunm2r, zunmqr. The prototype gives bitwise-identical results across storage orders, so the cross-layout checks in these could become exact wherever no other reordered kernel is on the path. dger is not on the ticket's reordered list: its rank-1 update has one operation per element.
- Script: `dgemv/impact.mjs`.
