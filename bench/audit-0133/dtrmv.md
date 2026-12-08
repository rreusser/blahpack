# dtrmv: ticket 0133 audit

Scratch: `bench/audit-0133/dtrmv/` (proto.js, check.mjs, bench.mjs, drv.F90, ftrmv). Repo untouched.

## Reference order

Write B = op(A) (B is upper for (U,N) and (L,T), lower for (L,N) and (U,T)). For every branch and both INCX paths, each output is one left-to-right chain that starts with the diagonal product, `x_i*B_ii` (`x_i` for unit diag):

- **B upper**, so (U,N) loops 10/30 and (L,T) loops 130/150: `x_i = (((x_i*B_ii + x_{i+1}*B_{i,i+1}) + x_{i+2}*B_{i,i+2}) + ...) + x_N*B_{iN}`, with j **ascending**.
- **B lower**, so (L,N) loops 50/70 and (U,T) loops 90/110: `x_i = ((x_i*B_ii + x_{i-1}*B_{i,i-1}) + x_{i-2}*B_{i,i-2}) + ... + x_1*B_{i1}`, with j **descending**.
- In the no-transpose branches the per-column products come from the axpy form (`X(I) = X(I) + TEMP*A(I,J)`) and the transpose branches use the dot form (`TEMP = TEMP + A(I,J)*X(I)`). Both give the same per-element chain, so folding the transpose into strides keeps the order.
- Without a transpose, a column with `X(J) = 0` is skipped: no diagonal product and no column update. This only matters for signed zeros and Inf/NaN.

## Where the shipped kernel departs

`lib/blas/dtrmv/lib/base.js` (after ticket 0156):

- **Upper, dot form** (row-major no-transpose, col-major transpose): **departs**, but only in the 4x4 corner. At lines 181-182, `s0 += (p1 + p2 + p3)` groups the in-block terms. The rectangle (line 189) and the remainder rows (line 218) are already ascending and correct.
- **Upper, axpy form** (col-major no-transpose, row-major transpose): **departs**. Line 248, `x[i] += (p0 + p1 + p2 + p3)`, adds the sum of four columns where the reference adds them one at a time. The corner (lines 259-261) is already left to right and correct, and so are the remainder columns.
- **Lower, dot form**: **departs** in two places. In the corner (lines 312-313) the terms are grouped and ascending, where the reference wants them descending. The rectangle loop (line 319) runs j = 0 up to i-1, where the reference wants i-1 down to 0. The remainder rows are correct.
- **Lower, axpy form**: **departs** in two places. Line 379 groups the four columns in ascending order, where the reference wants them one at a time, descending. In the corner (lines 392-393), s2 and s3 add the off-diagonal terms ascending, where the reference wants descending. The remainder columns are correct.
- **Zero-skip handling** (upperColumns/lowerColumns, the dot-form break to scalar rows): already in reference order.
- **Result:** the shipped kernel mismatches gfortran in 13010 of 18432 cases (all 8 branches).

## Oracle

`bench/dtrmv-opt/variants/v0-reference.js` is **bit-identical** to gfortran DTRMV (`-O2 -ffp-contract=off -march=armv8-a`) on all 8 uplo × trans × diag branches: 0 of 18432 cases mismatch. The Fortran was called with INCX in {1, 2, -1, -3}, so both of its INCX code paths were covered.

## Prototype

`bench/audit-0133/dtrmv/proto.js` is a copy of the shipped base.js with only the order changed (the changed lines are marked `PROTO`). The blocking, the dot/axpy selection and the zero-skip logic are unchanged.

- Upper dot corner: `s0 = s0 + p1 + p2 + p3` (left to right).
- Upper axpy rectangle: `x[i] = x[i] + p0 + p1 + p2 + p3`.
- Lower dot corner: descending, `s3 = s3 + B32*x2 + B31*x1 + B30*x0`.
- Lower dot rectangle: runs j = i-1 down to 0 (the pointers start at the end and decrement).
- Lower axpy rectangle: `x[i] = x[i] + p3 + p2 + p1 + p0`.
- Lower axpy corner: descending.

**Bit-identity: 0 of 18432 cases mismatch.** Every output entry was compared, NaN equal to NaN; the shipped kernel mismatches in 13010 of these cases and v0 in 0. The case matrix (`check.mjs dtrmv`):

- 8 branches.
- N in 0..33, 64 and 129.
- Four A layouts: col-major, row-major, negative strides, and a general layout with sa1 = 2 and sa2 = 2·(N+3)+1. These reach both the dot and the axpy form for every (uplo, trans).
- strideX in {1, 2, -1, -3}.
- Four data classes:
  - uniform;
  - mixed magnitudes, 1e±4 with random signs;
  - cancellation, with near-±1 entries of A and x mixing 1e8 and 1;
  - 30% zeros in x, which exercises the zero-skip paths.
- The entries of A outside the triangle, and the diagonal when diag = unit, are poisoned with NaN.

## Indicative timing

Measured on a noisy machine (other agents were running), col-major, non-unit, median of 5 interleaved processes, times in µs per call. `node .../dtrmv/bench.mjs <current|proto|ref> <n> [upper|lower] [no-transpose|transpose] [col|row]`; the combined table is in `bench/audit-0133/level2-timing.txt`.

| case | n | current | proto | ref (v0) | proto/current | current/ref |
|---|---|---|---|---|---|---|
| U,N (axpy) | 8 / 64 / 512 / 2048 | 0.040 / 1.02 / 62.0 / 1084 | 0.040 / 1.01 / 62.6 / 1050 | 0.080 / 2.33 / 132 / 2163 | 1.01 / 1.00 / 1.01 / 0.97 | 0.50 / 0.44 / 0.47 / 0.50 |
| L,N (axpy) | same | 0.040 / 1.00 / 62.3 / 1038 | 0.041 / 1.01 / 62.6 / 1040 | 0.080 / 2.34 / 132 / 2144 | 1.03 / 1.02 / 1.01 / 1.00 | 0.50 / 0.43 / 0.47 / 0.48 |
| U,T (dot) | same | 0.039 / 1.01 / 60.3 / 1030 | 0.040 / 1.01 / 60.2 / 1044 | 0.079 / 2.32 / 131 / 2122 | 1.03 / 1.00 / 1.00 / 1.01 | 0.49 / 0.44 / 0.46 / 0.49 |
| L,T (dot, now walks j downward) | same | 0.039 / 1.01 / 60.3 / 1039 | 0.040 / 1.01 / 60.3 / 1043 | 0.080 / 2.33 / 132 / 2140 | 1.03 / 1.00 / 1.00 / 1.00 | 0.49 / 0.44 / 0.46 / 0.49 |

- **No large-size cost above noise (±3%).** The prototype does the same number of flops and loads, and the four-wide fusion is kept.
- **Why it costs nothing:** in the axpy rectangle, `x + p0 + p1 + p2 + p3` is the same 4-add chain as `x + (((p0 + p1) + p2) + p3)`, and the chains for different rows are independent.
- The reversed lower-dot rectangle streams memory backwards at the same speed.
- At n = 8 the ratio reaches 1.03, also within noise.

## Recommendation

**Convert. This is a cheap, mechanical change.**

- Apply the prototype's edits: 9 expressions and one loop direction in base.js.
- Update DIFFERENCES.md to say "Verification tier: bit-identical".
- Gate `bench/dtrmv-opt/check.mjs` and test.validate.js bit for bit against v0 or the Fortran.
- Estimated effort: about 1 hour, including tests.

## Impact

Direct LAPACK callers of dtrmv (8): dlahr2, dgeqrt2, dlarzt, dsygs2, dtplqt2, dtpqrt2, dtrrfs, dtrti2.

- **Tests with tolerances that cite 0133 on a path through dtrmv:**
  - dlahr2 `test/test.strided.js:26` (normwise, also through dgemv and dlarfg→dnrm2);
  - dtpqrt2 `test/test.strided.js:238` (also through dgemv and dlarfg);
  - dgehrd (through dlahr2).
- **Probably blocked by other kernels:** dtrti2/dtrtri, dgeqrt2/dgeqrt and dtrrfs `test.validate.js` use property tolerances. They could become bit-exact against fixtures only if their other kernels (dgemv, dnrm2, dtrsv) are converted too.
- Converting dtrmv alone drops no tolerance; it removes one of the reordered kernels each of these tests depends on.
