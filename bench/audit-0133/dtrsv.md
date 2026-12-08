# dtrsv: ticket 0133 audit

Scratch: `bench/audit-0133/dtrsv/` (proto.js, check.mjs, bench.mjs, ftrsv; the Fortran driver is shared with `../dtrmv/drv.F90`). Repo untouched.

## Reference order

Write B = op(A). Each unknown is the right-hand side minus a left-to-right chain of products, then a division by the diagonal (a real division, not a reciprocal), for every branch and both INCX paths:

- **B upper**, so (U,N) loops 10/30 (axpy) and (L,T) loops 130/150 (dot): `x_i = ((((b_i - x_N*B_iN) - x_{N-1}*B_{i,N-1}) - ...) - x_{i+1}*B_{i,i+1}) / B_ii`. The products are subtracted with j **descending** from N.
- **B lower**, so (L,N) loops 50/70 and (U,T) loops 90/110: `x_i = (((b_i - x_1*B_i1) - x_2*B_i2) - ... - x_{i-1}*B_{i,i-1}) / B_ii`. The products are subtracted with j **ascending**.
- The chain starts from `b_i`; it is not a sum of the products that is subtracted afterwards.
- Without a transpose, an unknown that is zero when reached skips its division and its column update.

## Where the shipped kernel departs

`lib/blas/dtrsv/lib/base.js` (after ticket 0156):

- **Upper, dot form**: **departs** in three places.
  - Lines 227-230 and 242/257 accumulate `s` from 0 with j ascending (i+4..N-1). Lines 270-289 then compute `x - s - (corner terms ascending)`, where the reference starts from b and goes descending all the way.
  - The remainder rows (lines 314/323) run ascending, where the reference runs descending.
  - upperCorner (lines 38-70, the zero-skip re-solve) subtracts the corner terms ascending, where the reference subtracts them descending.
- **Upper, axpy form**: **departs**.
  - The corner (lines 361 and 368) subtracts ascending, where the reference subtracts descending.
  - The rectangle (line 419), `x[i] -= (p0 + p1 + p2 + p3)`, is grouped and ascending; the reference subtracts one at a time, descending (p3 first).
  - The skip-mask fold and the remainder columns are already correct.
- **Lower, dot form**: **departs**. Lines 453-456 and 464/479 accumulate from 0, and lines 496-515 then compute `x - s - corner`. The reference starts from b, so the terms are associated differently. The remainder rows (539/548) are correct.
- **Lower, axpy form**: **departs**. The rectangle (line 644), `x[i] -= (p0 + p1 + p2 + p3)`, is grouped. The corner (from line 579) and the remainder are already correct.
- **Result:** the shipped kernel mismatches gfortran in 14677 of 18432 cases (all 8 branches).

## Oracle

`bench/dtrsv-opt/variants/v0-reference.js` is **bit-identical** to gfortran DTRSV on all 8 branches: 0 of 18432 cases mismatch.

## Prototype

`bench/audit-0133/dtrsv/proto.js` is a copy of base.js with only the order changed (marked `PROTO`). The blocking, the 4x4 corners, the dot/axpy choice and the zero-skip machinery are unchanged.

- **Dot forms:** `s_k` starts at `x[jx+k]` (the right-hand side), and the loop does `s_k -= A*x` instead of `+=`. In the upper case the rectangle runs j = N-1 down to i+4. The corner is then `x3 = s3; x2 = s2 - B23*x3; x1 = s1 - B13*x3 - B12*x2; x0 = s0 - B03*x3 - B02*x2 - B01*x1` (upper) and stays ascending in the lower case.
- **Upper dot remainder rows:** descending.
- **upperCorner/lowerCorner:** take the reduced right-hand sides directly. In the axpy forms they are passed `x[...]` instead of 0. upperCorner subtracts descending.
- **Axpy rectangles:** `x[i] = x[i] - p3 - p2 - p1 - p0` (upper) and `x[i] = x[i] - p0 - p1 - p2 - p3` (lower). The upper axpy corner subtracts descending.

**Bit-identity: 0 of 18432 cases mismatch.** The shipped kernel mismatches in 14677 of these cases and v0 in 0. The case matrix is the same as for dtrmv:

- 8 branches.
- N in 0..33, 64 and 129.
- Four A layouts: col, row, negative and general.
- strideX in {1, 2, -1, -3}.
- Four data classes: uniform, mixed, cancellation, and 30% zeros in b (this exercises the skip corners and the zero-mode dot loops).
- The diagonal is ±[1,3] and the off-diagonal entries are halved.
- The unused triangle is poisoned with NaN.

## Indicative timing

Measured on a noisy machine, col-major, non-unit, median of 5 interleaved processes, times in µs per call; x is reset each call (an O(n) copy, the same for all variants). `node .../dtrsv/bench.mjs <current|proto|ref> <n> [upper|lower] [no-transpose|transpose] [col|row]`.

| case | n = 8 / 64 / 512 / 2048, proto/current | current/ref |
|---|---|---|
| U,N (axpy) | 0.99 / 1.02 / 1.01 / 1.03 (rerun at 2048 with 9 reps: 0.98) | 0.70 / 0.49 / 0.46 / 0.47 |
| L,N (axpy) | 1.00 / 1.02 / 1.01 / 1.02 (rerun at 2048 with 9 reps: 0.98) | 0.70 / 0.49 / 0.46 / 0.48 |
| U,T (dot, now walks j downward) | 0.99 / 1.01 / 1.01 / 1.03 | 0.70 / 0.49 / 0.46 / 0.48 |
| L,T (dot) | 1.00 / 1.01 / 1.01 / 1.09 (rerun with 7 reps: 512 0.995, 2048 0.999) | 0.70 / 0.49 / 0.46 / 0.47 |

The absolute times at n = 2048 are about 1.03 to 1.08 ms for current, 1.05 to 1.15 ms for proto, and 2.1 to 2.2 ms for ref.

- **No reproducible large-size cost.** Single runs at 2048 swing ±4% in both directions; on reruns the prototype comes out 0.98 to 1.00 of current.
- **Why:** the operation count is the same. Starting the dot sums from b removes one subtraction per row. The axpy chain `x - p3 - p2 - p1 - p0` has the same length as `x - (p0 + p1 + p2 + p3)`.

## Recommendation

**Convert. This is a cheap, mechanical change.**

- Apply the prototype's edits: two dot-form loops (initial value, sign, and direction for upper), the two corner helpers, two corner expressions, two rectangle expressions, and one remainder loop.
- Update DIFFERENCES.md to the bit-identical tier.
- Gate check.mjs and test.validate.js bit for bit.
- Estimated effort: 1 to 2 hours. The zero-skip corner code needs care, because its callers now pass reduced right-hand sides.

## Impact

Direct callers (3): dlatrs, dtrrfs, dsygs2. Through dlatrs: dgecon, dlaein, dlatrs3, dpocon, dtrcon.

- **dlatrs `test/test.strided.js:980`** compares the unscaled path (a plain DTRSV, about 197 of 576 family cases per ticket 0110) with the JS dtrsv bit for bit and with the reference only to 1e-13. With this change it could compare with the reference bit for bit, provided dlatrs's other kernels are already exact on that path.
- **dlaein `test/test.js:68`** is normwise. It also depends on dnrm2.
- **Also depend on it:** the dtrrfs, dtrcon, dgecon and dpocon `test.validate.js` property tolerances, and dlatrs3.
