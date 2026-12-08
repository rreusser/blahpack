# dgemm (ticket 0133 audit)

Scratch: `bench/audit-0133/dgemm/` (`check.mjs`, `drv.f90`, `proto.js`, `bench.mjs`, `timing.sh`, `summarize.mjs`, `check-results.txt`, `timing.txt`; `common.mjs` is the shared harness the zgemm/dsymm/zhemm audits import).

## Reference order

`data/lapack-3.12.1/BLAS/SRC/dgemm.f` (no zero-skip guards in 3.12.1).

- Quick return: `M = 0`, `N = 0`, or (`ALPHA = 0` or `K = 0`) and `BETA = 1`.
- `ALPHA = 0`: `C = 0` (BETA = 0) or `C = BETA*C`; return.
- **NN and NT (op(A) = A): axpy form.** Per column j: `C(:,j) = 0` if BETA = 0, `C(:,j) = BETA*C(:,j)` if BETA ≠ 1 (untouched if BETA = 1). Then for l = 1..K in order: `TEMP = ALPHA*op(B)(l,j)`; `C(i,j) = C(i,j) + TEMP*A(i,l)`. Per element: `c = beta*C (or 0); c = c + (alpha*b_lj)*a_il` for l ascending. With K = 0 (and BETA ≠ 1) the element is just `BETA*C` or 0.
- **TN and TT (op(A) = A**T): dot form.** `TEMP = 0; TEMP = TEMP + A(l,i)*op(B)(l,j)` for l = 1..K; then `C = ALPHA*TEMP` (BETA = 0) or `C = ALPHA*TEMP + BETA*C`. With K = 0 the element is `ALPHA*0 (+ BETA*C)`: a signed-zero difference from plain `BETA*C`.

## Where the shipped kernel departs

`lib/blas/dgemm/lib/base.js` uses one dot-form kernel for all four cases: accumulators start at 0 (lines 123-126), sum `a*b` over a K-panel (133-141), and write `alpha*c + bz*C` (143-162; edges 167-178, 183-194), with `bz = beta` on the first K-panel and `1` on later ones (104-108, KC = 256).

| branch | status | cause |
|---|---|---|
| NN, NT | **departs** (396/524 and 388/532 runs mismatch) | dot form where the reference is axpy form: C enters at the end instead of being the running sum, alpha is applied once to the sum instead of per term (lines 123-162, 167-194). |
| TN, TT, K ≤ 256 | identical | the tile is exactly the reference dot form. |
| TN, TT, K > 256 | **departs** (all K>256 runs) | K-panels (104-108): `C = alpha*s2 + (alpha*s1 + beta*C)` instead of `alpha*(s1+s2) + beta*C`. |
| TN, TT, K = 0, alpha ≠ 0 | **departs** in signed zeros (36/108, 28/96 runs) | lines 86-96 treat K = 0 like alpha = 0 (`C = beta*C` / `+0`); the reference writes `ALPHA*0 + BETA*C` / `ALPHA*0`. |
| alpha = 0, quick returns | identical | |

## Oracle

`bench/dgemm-opt/variants/v0-reference.js` is bit-identical to gfortran (`-O2 -ffp-contract=off -march=armv8-a`, the `test/run_fortran.sh` flags) on every branch: 808 cases x 4 storage layouts = 3232 runs, 0 mismatches (seed 12345), and 0 again on seed 777. Cases: all 4 transpose combos; each of M, N, K swept over 0..33, 64, 129 (others random small); M = N = K = s; 25 alpha x beta specials (0, ±1, 0.5, other) with K > 0 and K = 0; K in {255, 256, 257, 300, 513} (KC crossings), M = 130/133 (MC), N = 66/70/131 (NC); mixed-magnitude data (2^±30), small integers with 1e-16 perturbations, ±0.

## Prototype

`bench/audit-0133/dgemm/proto.js`: the shipped 4x4 register tile and MC/NC/KC blocking, split into two functions by `transa`:

- `axpyForm` (NN, NT): the tile **loads C** into its 16 accumulators (`beta*C`, or 0 when beta = 0, on the first K-panel; plain `C` on later panels, so C is the running accumulator across panels) and accumulates `c += (alpha*b)*a`. `alpha*B` for the 4-column tile of the current K-panel is packed once per (ic, j) into an 8 KiB module buffer `PB` and reused by every row tile, so the extra multiply is off the inner loop. Edge rows/columns: same, scalar.
- `dotForm` (TN, TT): the shipped tile unchanged, except it **does not split K** (the dot sum lives in registers and cannot pass through C). MC/NC blocking kept.
- K = 0: NN/NT scale C; TN/TT go through `dotForm` (writes `alpha*0 + beta*C`).

Bit-identity against gfortran (`check.mjs`): every branch above, layouts col-major (with LD padding), row-major, negative strides (col and row), and general strides/offsets mixed independently for A, B, C (4 layout combos per case), NaN-poisoned padding (checked untouched), A and B checked unwritten. Seeds 12345, 777: 3232 runs each, **0 mismatching bits**. Seed 5 with 1% Inf/-Inf/NaN inputs: 3232 runs, 0 mismatches (v0 also 0; current 924).

## Indicative timing

Median of 5 interleaved processes (each the median of 9 batches), n x n x n, col-major, alpha 0.7, beta 0.9; other audits were running, so noisy. `node dgemm/bench.mjs <current|proto|ref> <n> [NN|NT|TN|TT] [col|row]`; `dgemm/timing.sh` reruns the sweep, `node dgemm/summarize.mjs dgemm/timing.txt` tabulates.

| n | op | ref us | current us | proto us | proto/current | current/ref |
|---|---|---|---|---|---|---|
| 8 | NN | 0.8151 | 0.1802 | 0.2286 | 1.269 | 0.221 |
| 8 | NT | 0.8142 | 0.1819 | 0.2298 | 1.263 | 0.223 |
| 8 | TN | 0.7683 | 0.1798 | 0.1763 | 0.981 | 0.234 |
| 8 | TT | 0.7852 | 0.1766 | 0.1751 | 0.992 | 0.225 |
| 32 | NN | 36.53 | 8.349 | 8.861 | 1.061 | 0.229 |
| 32 | NT | 36.57 | 8.350 | 8.868 | 1.062 | 0.228 |
| 32 | TN | 36.25 | 8.355 | 8.423 | 1.008 | 0.230 |
| 32 | TT | 36.30 | 8.313 | 8.390 | 1.009 | 0.229 |
| 128 | NN | 2188 | 504.1 | 493.4 | 0.979 | 0.230 |
| 128 | NT | 2189 | 503.2 | 493.1 | 0.980 | 0.230 |
| 128 | TN | 2203 | 503.3 | 506.3 | 1.006 | 0.228 |
| 128 | TT | 2205 | 505.0 | 509.2 | 1.008 | 0.229 |
| 512 | NN | 1.327e+5 | 3.434e+4 | 3.413e+4 | 0.994 | 0.259 |
| 512 | NT | 1.339e+5 | 3.699e+4 | 3.398e+4 | 0.919 | 0.276 |
| 512 | TN | 1.330e+5 | 3.207e+4 | 3.216e+4 | 1.003 | 0.241 |
| 512 | TT | 1.511e+5 | 3.424e+4 | 3.521e+4 | **1.028** | 0.227 |

- Large sizes: parity on NN/NT/TN. **TT at 512 is +2.8%**, the only large-size entry over 2%; TT/TN is the branch that lost K-blocking (each 4x4 tile now streams the whole K for A and B; at K = 512 the A row-block is 128 x 512 doubles = 512 KiB, out of L1). May be noise (TN, same change, is +0.3%); the quiet re-time should check TT and TN at 512 and above. If real, the fix is a scratch MC x NC panel of dot accumulators carried across K-panels (still exact: the sum is unchanged, only where it waits).
- Small sizes: NN/NT +27% at n = 8 and +6% at 32: the alpha*B pack and the C loads cost more than they save on a tiny K. An unpacked path (alpha multiply inline, `proto-inline.js`, ~10% slower at 512) for K below ~16 would recover most of it.
- An inline-alpha variant (`dgemm/proto-inline.js`, alpha*B in the inner loop) is 8-10% slower at 512; packing alpha*B is what makes the axpy form free.

## Recommendation

**Convert.** Two functions (axpy form for op(A) = A with C loaded into the tile and alpha*B packed; the existing dot form for op(A) = A**T without K-panels), about 120 changed lines; v0 stays the oracle and already matches gfortran, so the `bench/dgemm-opt` gate can go from `TOL = 1e-9` to bit-identity. Caveat: re-time TT/TN at 512+ (possible ~3%; cure described above), and consider a small-K path for the n = 8 cost. The TN/TT K = 0 signed-zero difference is fixed by the same change. Estimated effort: half a day including fixture tests and a `Changed`/`Fixed` changelog entry (results change in the last bit).

## Impact

- 36 direct callers in `lib/` (dgbtrf, dgebrd, dgehrd, dgelqt3, dgelss, dgeqrt3, dgesvd, dgetrf, dgetrf2, dgetri, dlahr2, dlaqps, dlaqr2, dlaqr5, dlarfb, dlarfb_gett, dlarft, dlarzb, dlatrs3, dlauum, dorm22, dpbtrf, dpotrf, dsfrk, dsytrf_aa, dsytri2x, ...), 107 modules depend on it transitively (`bench/audit-0133/impact.txt`).
- Tests citing ticket 0133 above dgemm (20): dgbtrf, dgehrd, dgelqf, dgemqrt, dgeqrf, dgeqrfp, dgeqrt, dggrqf, dlahr2, dlaqr4, dlarfb, dlatsqr, dormlq, dormql, dormrq, dpbtrf, dposvx, dsygv, dtfsm, dtrevc3 (all `test/test.strided.js`). **None can drop its tolerance on dgemm alone**: each also sits above another reordered kernel (dtrmm, dtrsm, dgemv, dnrm2, dsyrk, dtrmv, ...; listed per test in `impact.txt`). dlarfb, dgemqrt and dgbtrf/dtfsm need only dtrmm/dtrsm besides dgemm; dlaqr4 needs only dnrm2.
- dgemm's own `test.strided.js` compares fixtures at 1e-14; it could compare bits.
