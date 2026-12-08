# zgemm (ticket 0133 audit)

Scratch: `bench/audit-0133/zgemm/` (`check.mjs`, `drv.f90`, `proto.js`, `ref-fixed.js`, `bench.mjs`, `timing.sh`, `check-results.txt`, `timing.txt`; harness in `../dgemm/common.mjs`).

## Reference order

`data/lapack-3.12.1/BLAS/SRC/zgemm.f`. Complex products are gfortran's inline form (`-fcx-fortran-rules`): `x*y = (xr*yr - xi*yi, xr*yi + xi*yr)`, a complex sum is componentwise; `DCONJG` negates the imaginary part (exact). Complex multiplication is bitwise commutative, so only the grouping matters.

- Quick return: `M = 0`, `N = 0`, or (`ALPHA = 0` **or `K = 0`**) and `BETA = (1,0)`.
- `ALPHA = 0`: `C = 0` or `C = BETA*C`.
- **NN, NT, NC (op(A) = A): axpy form.** Per column: `C = 0` (BETA = 0), `C = BETA*C` (BETA ≠ 1), untouched (BETA = 1); then for l = 1..K: `TEMP = ALPHA*op(B)(l,j)` (op = conj for NC), `C(i,j) = C(i,j) + TEMP*A(i,l)`. Per element: `c = beta*C | 0 | C; c = c + (alpha*b_lj)*a_il`, l ascending.
- **TN, TT, TC, CN, CT, CC (op(A) = A**T or A**H): dot form.** `TEMP = 0; TEMP = TEMP + op(A)(l,i)*op(B)(l,j)`, l ascending; then `C = ALPHA*TEMP` (BETA = 0) or `C = ALPHA*TEMP + BETA*C`, i.e. real part `(ar*tr - ai*ti) + (br*cr - bi*ci)`: the two complex products are formed, then added.

## Where the shipped kernel departs

`lib/blas/zgemm/lib/base.js`: one 2x2 dot-form tile for all nine cases (zero-init 134-141, sum 144-163, combine 164-191; edge columns 195-221, edge rows 223-249), no K-panels.

| branch | status | cause |
|---|---|---|
| NN, NT, NC | **departs** (412/500, 520/580, 492/536 runs) | dot form where the reference is axpy form: alpha applied once to the sum, C added at the end (lines 134-191, 199-219, 227-247). |
| TN, TT, TC, CN, CT, CC, beta ≠ 0 | **departs** (196-232 of 540-584 runs each) | the combine sums the four real products left to right: `(alphaR*sR) - (alphaI*sI) + (betaR*cR) - (betaI*cI)` (lines 179-190, 217-218, 245-246) instead of `(alpha*temp) + (beta*c)`. The K-sum itself is the reference's. |
| same, beta = 0 | identical | `C = alpha*temp`. |
| any, K = 0, beta = (1,0) | **departs; a real bug** | the quick return (64-75) lacks `K = 0`, so C is recomputed as `alpha*0 + 1*C`: -0 becomes +0, and a C entry (Inf, 2) becomes (Inf, NaN) (`1*cI + 0*cR`; reproduced on the shipped base.js). The reference leaves C untouched. |
| NN/NT/NC, K = 0, beta ≠ 1 | signed zeros | `((0 - 0) + br*cr) - bi*ci` vs `br*cr - bi*ci`. |
| alpha = 0 | identical | |

## Oracle

`bench/zgemm-opt/variants/v0-reference.js` is **not** bit-identical to gfortran: 1368/7920 runs differ (seed 777). Its NN/NT/NC branches are exact; its six transposed branches use the same left-to-right combine as base.js (`(alphaR * tempR) - (alphaI * tempI) + (betaR * cR) - (betaI * cI)`), and it lacks the `K = 0` quick return. `zgemm/ref-fixed.js` (v0 with those two things fixed: 12 combine lines parenthesized, the quick-return condition) is bit-identical: 0/7920 on seeds 777, 99, and 5 with 1% Inf/NaN inputs. The oracle should be fixed before it gates anything at bit level.

## Prototype

`bench/audit-0133/zgemm/proto.js`, the shipped 2x2 tile with:

- `axpyForm` (op(A) = A): the tile loads C (`beta*C`, 0, or C as is for beta = (1,0), which must be skipped: `(1,0)*C` is not C for -0/Inf entries) and accumulates `c += temp*a`; `temp = alpha*op(B)(l,j)` is computed once per (l, column pair) into a packed buffer (4K doubles, grown on demand) and reused by every row pair.
- `dotForm` (op(A) = A**T/A**H): the shipped tile with the combine grouped as `(alpha*t) + (beta*c)`.
- Quick return on `(alpha = 0 or K = 0) and beta = (1,0)`; `K = 0` with op(A) = A scales C.

Bit-identity against gfortran: 1980 cases x 4 layouts = 7920 runs per seed, all nine op combinations x {alpha = 0, K = 0, beta = 0, general}, each of M, N, K over 0..33, 64, 129, complex alpha/beta from {0, 1, -1, 0.5, i, 0.3-0.7i, random}, K in {255, 257, 300}, M = 130, N = 66, col/row/negative/general strides independently for A, B, C, NaN-poisoned padding, A and B checked unwritten. Seeds 777 and 99: **0 mismatching bits**; seed 5 with 1% Inf/-Inf/NaN inputs: 0.

## Indicative timing

Median of 5 interleaved processes, n x n x n, col-major, alpha (0.7, 0.2), beta (0.9, -0.1). `node zgemm/bench.mjs <current|proto|ref> <n> [NN|NC|TN|CN|...] [col|row]`; `zgemm/timing.sh`, then `node dgemm/summarize.mjs zgemm/timing.txt`.

| n | op | ref us | current us | proto us | proto/current | current/ref |
|---|---|---|---|---|---|---|
| 8 | NN | 1.099 | 0.6812 | 0.7074 | 1.038 | 0.620 |
| 8 | NC | 1.100 | 0.6767 | 0.7073 | 1.045 | 0.615 |
| 8 | TN | 1.039 | 0.6772 | 0.7164 | 1.058 | 0.652 |
| 8 | CN | 1.035 | 0.6755 | 0.7149 | 1.058 | 0.653 |
| 32 | NN | 55.88 | 33.66 | 30.74 | 0.913 | 0.602 |
| 32 | NC | 55.87 | 33.72 | 30.68 | 0.910 | 0.604 |
| 32 | TN | 54.15 | 33.68 | 33.82 | 1.004 | 0.622 |
| 32 | CN | 53.17 | 33.88 | 34.05 | 1.005 | 0.637 |
| 128 | NN | 3500 | 2102 | 1829 | 0.870 | 0.601 |
| 128 | NC | 3495 | 2109 | 1831 | 0.868 | 0.603 |
| 128 | TN | 3383 | 2100 | 2077 | 0.989 | 0.621 |
| 128 | CN | 3391 | 2110 | 2075 | 0.983 | 0.622 |
| 512 | NN | 2.151e+5 | 1.315e+5 | 1.193e+5 | 0.907 | 0.611 |
| 512 | NC | 2.214e+5 | 1.348e+5 | 1.216e+5 | 0.902 | 0.609 |
| 512 | TN | 2.081e+5 | 1.313e+5 | 1.313e+5 | 1.000 | 0.631 |
| 512 | CN | 2.079e+5 | 1.308e+5 | 1.305e+5 | 0.998 | 0.629 |

No large-size cost: the axpy form is 9-13% **faster** at 128-512 (packing `alpha*op(B)` takes the conjugation and one operand's strided loads out of the inner loop); the dot form is unchanged. n = 8: +4 to +6% (packing/branch overhead).

## Recommendation

**Convert.** Small change (axpy-form function for op(A) = A, one regrouped combine expression in three places, the `K = 0` quick return); faster at every size from 32 up. Fix v0 the same way (`ref-fixed.js`) so it is an exact oracle. The `K = 0, beta = 1` NaN is a `Fixed` changelog entry on its own (a caller with K = 0 and Inf in C saw NaN appear in C); the rest is a last-bit change. Estimated effort: half a day.

## Impact

- 37 direct callers (zgbtrf, zgebrd, zgehrd, zgelqt3, zgelss, zgeqrt3, zgesvd, zgetrf, zgetrf2, zgetri, zhetrd_he2hb, zhetri2x, zhetri_3x, zhfrk, zlahef_rook, zlahr2, zlaqps, zlaqr2, zlaqr3, zlaqr5, zlarfb, zlarfb_gett, zlarft, zlarzb, zlauum, ...), 108 transitive dependents (`bench/audit-0133/impact.txt`).
- Tests citing ticket 0133 above zgemm (28): zgbtrf, zgebrd, zgelqf, zgemlqt, zgeqrf, zgeqrfp, zgesv, zgesvx, zgges, zggrqf, zhetrd_he2hb, zhetri2, zhetri_3x, zlaqps, zlaqr2, zlaqr3, zlaqr5, zpbsvx, zpbtrf, zposv, zposvx, zpotrf, zsytrf_aa, zsytri2, zsytri2x, zsytri_3x, ztpmqrt, zungtr. None depends on zgemm alone; the next kernels needed are ztrsm (zgbtrf, zgesv), ztrmm (zgemlqt, ztpmqrt), dznrm2 (zlaqr5), zgemv (zsytrf_aa), zherk+ztrsm (zposv, zpotrf), or dznrm2+zgemv (zgebrd, zlaqps).
- zgemm's own `test.strided.js` compares fixtures at 1e-14 relative; it could compare bits.
