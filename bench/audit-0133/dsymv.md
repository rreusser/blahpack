# dsymv — ticket 0133 audit

Scratch dir: `bench/audit-0133/dsymv/` (shared harness in `../dgemv/harness.mjs`, `../dgemv/common.mjs`).

## Reference order

`data/lapack-3.12.1/BLAS/SRC/dsymv.f`. The unit-increment and general branches have identical arithmetic.

- **Quick return**: N = 0 or (ALPHA = 0 and BETA = 1). **BETA**: Y = 0 if BETA = 0, else Y = BETA*Y. Then ALPHA = 0 returns.
- **UPLO = 'U'**: for J = 1..N: TEMP1 = ALPHA*X(J), TEMP2 = 0. For I < J: Y(I) = Y(I) + TEMP1*A(I,J) and TEMP2 = TEMP2 + A(I,J)*X(I). Then `Y(J) = Y(J) + TEMP1*A(J,J) + ALPHA*TEMP2`, i.e. `(Y + t*a_jj) + alpha*TEMP2`.
  Per element: `y_i = (((y_i + t_i*a_ii) + alpha*s_i) + t_{i+1}*a_{i,i+1}) + ... + t_N*a_{iN}` with `s_i = ((0 + a_1i*x_1) + ...) + a_{i-1,i}*x_{i-1}`.
- **UPLO = 'L'**: for J: TEMP1 = ALPHA*X(J), TEMP2 = 0, Y(J) = Y(J) + TEMP1*A(J,J). For I > J: Y(I) = Y(I) + TEMP1*A(I,J) and TEMP2 = TEMP2 + A(I,J)*X(I). Then Y(J) = Y(J) + ALPHA*TEMP2.
  Per element: `y_i = ((((y_i + t_1*a_i1) + ...) + t_{i-1}*a_{i,i-1}) + t_i*a_ii) + alpha*s_i` with `s_i = sum_{k>i} a_ki*x_k` from 0, in k order.

The two triangles split each row differently. In upper, the terms right of the diagonal get alpha per term (axpy) and the terms above it get alpha once (dot); lower is the mirror image.

## Where the shipped kernel departs

`lib/blas/dsymv/lib/base.js`:

- **Symmetry normalization (lines 83–93)**: the kernel uses whichever triangle orientation has the smaller inner stride. For uplo = upper on row-major (or lower on row-major) it runs the other triangle's algorithm on the transposed view. That swaps which half of each row is the axpy part and which is the dot part, so the order is entirely different (alpha placement and the set of terms in each accumulator). **Departs** for every row-major call.
- **Upper kernel (col-major upper, or row-major lower)**: departs at line 118, `y += (t0*a0 + t1*a1 + t2*a2 + t3*a3)` grouped; at lines 131, 137, 145 and 155, `y += (t*a_jj + alpha*s)` grouped (the reference is `(y + t*a_jj) + alpha*s`); at lines 144 and 154, `s += (p0 + p1 [+ p2])` grouped; and at line 174 (remainder columns), the same diagonal grouping. The accumulators s0..s3 over the rectangular rows are otherwise in order.
- **Lower kernel**: departs at line 234 (grouped 4-term y update) and at lines 199 and 208 (grouped corner sums into s0 and s1). The corner y updates, the final `y += alpha*s` (246–249) and the remainder (255–272) are identical.
- beta / quick returns: identical.

Against gfortran (748 cases × 5 layouts): `current` is bit-identical in 138/374 upper cases on col/gen/negcol layouts, 96/374 upper row/negrow, 173/374 lower col-like and 108/374 lower row-like. The matches are small N and alpha = 0 or beta special cases.

## Oracle

**`bench/dsymv-opt/variants/v0-reference.js` is NOT bit-identical to gfortran for UPLO = 'U'.** Its line `y[ jy ] += (temp1 * A[ia + j*sa1]) + (alpha * temp2)` groups the diagonal update. The reference evaluates `(Y(J) + TEMP1*A(J,J)) + ALPHA*TEMP2`. It matched in 221/374 upper cases on every layout and failed in 153; the first failure is N = 2, alpha = −1. **UPLO = 'L' is bit-identical** (374/374, all layouts). The fix is one line: `y[ jy ] = y[ jy ] + ( temp1 * A[...] ) + ( alpha * temp2 )`. The prototype's scalar remainder loop is exactly that and matches gfortran. The same slip exists in `bench/zhemv-opt/variants/v0-reference.js` (see zhemv.md). bench/dsymv-opt/check.mjs therefore gates `current` against an oracle that is itself off by rounding in the upper case.

## Prototype

`bench/audit-0133/dsymv/proto.js`:

1. **No symmetry normalization**: `uplo` selects the reference's order.
2. **Column kernels** (`colUpper`, `colLower`) are base.js's four-column blocking with every grouped sum written left to right (`y = y + p0 + p1 + p2 + p3`, `y = y + t*a_jj + alpha*s`, `s = s + p0 + p1`). They are used for col-major, and for row-major with N < 128, where the strided walk fits in cache and is as fast.
3. **Row kernels** (`rowUpper`, `rowLower`) handle row-major with N ≥ 128. They compute the same per-element chains walked along A's unit-stride rows, four rows per pass, and keep the reference's TEMP2s in a per-call `Float64Array(N)`.
   - Upper: `y_i = (y_i + t_i*a_ii) + alpha*s_i`, then `+ t_j*a_ij` for j > i, while `s_j = s_j + a_ij*x_i + a_{i+1,j}*x_{i+1} + ...` in row order.
   - Lower: `y_i = y_i + sum_{j<i} t_j*a_ij + t_i*a_ii`, with `s_j` accumulated in row order and `y_j += alpha*s_j` at the end.
   Without them, row-major N = 2048 costs 2.3x (3003 µs against 1281 µs).

**Bit-identity vs gfortran: 0 mismatching bits.** The matrix is 748 cases: N ∈ 0..33 ∪ {64, 129}, 3 random instances each, × {U, L} × incx/incy ∈ {(1,1), (−1,2), (3,−2)} × random alpha/beta from {0, 1, −1, 0.5, random}, plus a 5×5 alpha×beta grid at N = 7 and 9. Data has mixed magnitudes, zeros and cancellation, and the unreferenced triangle is set to NaN. Each case runs on 5 layouts (col, row, general strides, negative col, negative row) with NaN-poisoned padding: 3740 runs, all bit-identical. This holds with `ROWS=0` (column kernels on every layout), `ROWS=1` (row kernels on every row-major size) and the default threshold.

## Indicative timing

Interleaved processes, median of 5; µs per call. Square n×n with full storage, alpha = 0.7, beta = 0.3. Noise is about ±3%.

| uplo/layout | n | ref | current | proto | proto/cur | cur/ref |
|---|---|---|---|---|---|---|
| U/col | 8 | 0.0899 | 0.0473 | 0.0462 | 0.978 | 0.526 |
| U/col | 64 | 3.256 | 1.449 | 1.398 | 0.965 | 0.445 |
| U/col | 512 | 187.5 | 83.51 | 80.67 | 0.966 | 0.445 |
| U/col | 2048 | 3015 | 1383 | 1366 | 0.988 | 0.459 |
| U/row | 8 | 0.0896 | 0.0467 | 0.0462 | 0.988 | 0.521 |
| U/row | 64 | 3.243 | 1.387 | 1.385 | 0.999 | 0.428 |
| U/row | 512 | 190.1 | 80.77 | 77.30 | 0.957 | 0.425 |
| U/row | 2048 | 7206 | 1320 | 1262 | 0.956 | 0.183 |
| L/col | 8 | 0.0868 | 0.0464 | 0.0449 | 0.968 | 0.535 |
| L/col | 64 | 3.201 | 1.385 | 1.374 | 0.992 | 0.433 |
| L/col | 512 | 188.8 | 81.82 | 80.79 | 0.987 | 0.433 |
| L/col | 2048 | 2982 | 1336 | 1371 | 1.026 | 0.448 |
| L/row | 8 | 0.0866 | 0.0481 | 0.0454 | 0.943 | 0.556 |
| L/row | 64 | 3.215 | 1.444 | 1.367 | 0.947 | 0.449 |
| L/row | 512 | 190.5 | 83.55 | 79.63 | 0.953 | 0.439 |
| L/row | 2048 | 8120 | 1400 | 1414 | 1.010 | 0.172 |

No large-size cost above 2% except L/col 2048 at 1.026. That is within the noise seen elsewhere (a run 10 minutes earlier gave 1.023, and the same code at 512 gives 0.987). If it is real, the likely cause is the serial 4-add chain into y in the rectangular loop, against the current grouped form, which lets 3 of the adds run off the y dependency. That chain is inherent in the reference order. In an earlier run the row kernels without a size threshold cost 1.44–1.56x at n = 8 (scratch allocation plus a second polymorphic path). The N ≥ 128 threshold removes that.

Bench: `node bench/audit-0133/dsymv/bench.mjs <current|proto|ref> <n> [upper|lower] [col|row]`; `bench-all.mjs` interleaves. Raw output: `final-bench.txt`.

## Recommendation

**Convert.** The fixes are about 15 association edits plus dropping the symmetry normalization, and two new row-walk kernels (about 150 lines) that keep row-major large-N speed. Fix `v0-reference.js` upper (one line) and gate `current` against it at zero tolerance. About a day including fixtures (`reference_order` cases for both uplo values and a row-major case) and DIFFERENCES.md. The caveat is the same as dgemv: an O(N) per-call scratch on row-major N ≥ 128. Without it, row-major large N is exact but 2.3x slower.

## Impact

- 7 LAPACK base.js import dsymv directly; 16 reach it transitively.
- Tests citing 0133 that reach dsymv: dposvx, dsygv, dsytrd. None of them reaches dsymv alone; they also go through dsyr2k/dtrmm/dtrsm and similar.
- Tests and DIFFERENCES that name dsymv's reordering: `lib/lapack/dsytd2/test/test.validate.js:212` (layout-invariance deferred to backward error because "dsymv/dsyr2 reorder across storage order"; dsyr2 is not on the reordered list), dsytrd, dsytri. dsytd2 is the clearest win: its path is dsymv + dsyr2 + dlarfg (dnrm2), and its cross-layout fuzz could become exact once dsymv converts, if dnrm2 converts too (or for N small enough that dnrm2 stays layout-independent; dnrm2 of a strided vector is the same sequence in any storage).
