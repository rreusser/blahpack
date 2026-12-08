# ztrsm: ticket 0133 audit

Scratch: `bench/audit-0133/ztrsm/` (prototype `proto.js`, earlier step `proto-1x2.js`; bench `bench.mjs`; gfortran driver `fort`); shared harness in `../common/`.

## Reference order

Same structure as dtrsm, complex. Products `(p·r − q·s, p·s + q·r)`, commutative bit for bit; complex division is GCC's Smith form (`-fcx-fortran-rules`), which `lib/cmplx.js` `cdivTo` reproduces (the oracle, which uses it, matches gfortran on every case below, including `ONE/A(J,J)` and `ONE/DCONJG(A(K,K))`). `op` = A or conj(A).

| branch | x(i,j), left to right |
|---|---|
| L N U/L | `α·b` if α ≠ (1,0), `− x_k·a_ik` far → near (k = M … i+1 / 1 … i−1), then `/ a_ii` (division, inside the `x_k ≠ 0` skip). |
| L T/C U | `TEMP = α·b_i` (always, no α ≠ 1 guard), `− op(a_ki)·x_k`, k = 1 … i−1 (far → near), `/ op(a_ii)`. |
| L T/C L | same, k = i+1 … M (**near → far**). |
| R N U | `α·b` if α ≠ (1,0), `− a_kj·x_ik`, k = 1 … j−1 (far → near), then `(ONE/a_jj)·` (reciprocal multiply). Skip when `a_kj = (0,0)`. |
| R N L | same, k = j+1 … N (**near → far**). |
| R T/C U/L | `y = (ONE/op(a_jj))·(b − op(a_jk)·y_k …)` from the **unscaled** b, far → near (k = N … j+1 / 1 … j−1); then `α·y` if α ≠ (1,0). |

Ascending (near → far) branches: (L,T,L), (L,C,L), (R,N,L), as in dtrsm.

## Where the shipped kernel departs

`lib/blas/ztrsm/lib/base.js` (finite path; `referenceOrder` at 54-537 is exact):

- 2x2 tile, all branches: accumulated from 0 (877-878) over l ascending from i0+2 (886-897), then `x = b − c − u·x1` (923-924, 941-942 and the column j+1 copy): partial-sum association and ascending order, where six of eight branch families sum far → near one term at a time.
- (R,T/C): α applied at the start (`scaleB`, 774) where the reference applies it after the solve and updates with the unscaled y.
- Right reciprocal and left division are already the reference's (corner and remainders), and the α ≠ (1,0) guard is kept.
- Bit-identical: the remainder row (998-1044) and remainder columns (1050-1088) for the ascending branches (L,T/C,L) and (R,N,L), plus short rows. Measured with M = 11: L T/C L rows 9-10, R N L columns 9-10, (L,·,U)/(L,N,L) rows with ≤ 1 term; R T/C none.
- Against gfortran: 15654 of 21312 cases differ.

## Oracle

`bench/ztrsm-opt/variants/v0-reference.js` is bit-identical to gfortran on all 24 branches: 21312 col-major cases (α ∈ {0, (1,0), (−1,0), (0.5,0), (0.736…,−1.319…), (0,1)}, 74 sizes, 2 seeds), 0 mismatches; 106560 layout cases, 0 mismatches.

## Prototype

`bench/audit-0133/ztrsm/proto.js` (everything before the tiled loop unchanged). Changes:

1. Descending branches: the 2x2 complex tile is kept; accumulators start at `α·b` (or b), the uniform loop runs l = MM−1 down to i0+2, then the corner.
2. Ascending branches: one row at a time, 4 complex columns at once (1x4 complex kernel; 1x2 for the first, verified, block and the remainder; one column for the last odd column).
3. (R,T/C): solve with unscaled B, then a final pass `α·y` when α ≠ (1,0).

Results: 0 mismatches against gfortran in 21312 col-major cases, 0 against v0 in 106560 layout cases. With exact zeros (`ZEROS=1`): 383 cases differ, all only in the sign of a zero result (zero skips).

## Indicative timing

Machine shared with other benchmarking agents: interleaved processes, median of 5 (combos: 3-5), M = N = n, col-major, non-unit, alpha = 0.7 (complex 0.7+0.3i). "all" = mean per call over the side x uplo x transa combos run in one process (complex: N and T plus LUC, RLC); single-combo rows run one combo per process. Microseconds per call. Rerun: `node bench/audit-0133/<kernel>/bench.mjs <ref|current|proto> <n> [combo|all] [alpha]`, or `node bench/audit-0133/common/timeall.mjs <kernel> "8 32 128 512" 5`.

| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.900 | 0.742 | 0.831 | 0.82 | **1.12** |
| 32 | 36.4 | 25.5 | 25.5 | 0.70 | 1.00 |
| 128 | 2149 | 1666 | 1386 | 0.78 | 0.83 |
| 512 | 131376 | 103446 | 89549 | 0.79 | 0.87 |

Single combos, proto/current, n = 128 / 512: L L T (ascending) 1.07 / 1.035, R L N (ascending) 1.06 / 1.05, R U T 1.03 / 1.02; at n = 256: LUN 1.00, LLN 0.99, LUT 0.99, LUC 0.99, RUN 0.99, RUT 0.99, RLT 1.01, LLT 1.14 and RLN 1.19 (with the 1x2 row kernel, before widening it to 1x4).

Large-size cost: the ascending branches (L,T/C,L) and (R,N,L) 3.5-7% with the 1x4 complex row kernel (complex arithmetic has twice the flops per load, so the one-row kernel costs far less than in dtrsm); the rest at noise. The mix is 13-17% faster than current at n = 128-512 (current is only 1.3x faster than the reference here; the mix slows its tiled path); single combos are the reliable numbers. n = 8 +12%: the one-row kernel solves every row of the ascending branches, and (R,T/C) adds a final α pass.

## Recommendation

**Convert.** All 24 branches bit-identical on finite data (0 of 21312 + 106560), value-identical with exact zeros. Large-size cost: noise for the descending branches, 3.5-7% for the three ascending ones, which can probably be cut by a wider (1x6 or 1x8 complex) row kernel. Effort: about a day; the complex division already goes through `cmplx.divTo`, which matches gfortran's ZTRSM division bit for bit (left: `B/A(I,I)`; right: `ONE/A(J,J)` then a product).

## Impact

Direct LAPACK callers: 23 (zgbtrf, zgetrf, zgetrf2, zgetri, zhegv, zhegvx, zhetrs2, zhetrs_3, zpbtrf, zlaunhr_col_getrfnp(2), zpftrf, zpotrf2, zpotrs, zsytrs_3, zsytrs2, ztfsm, ztrtrs, zunhr_col, zgetrs, zhegst, zpotrf, ztrtri); 57 transitively.

Tests that cite ticket 0133: 162 LAPACK modules (`grep -rl 0133 lib/lapack/*/test/`). An import-graph walk (`common/impact.mjs`) over lib/*/*/lib/base.js finds which of them reach a trmm/trsm kernel:

- Only trmm/trsm among the reordered kernels (could go exact with this change alone): **zhetrs2, zpotrs, zsytrs2** (ztrsm) and **ztrtri** (ztrmm, ztrsm). zhetrs2's test.strided.js documents a tolerance because "`ztrsm` accumulates in a different order" (line ~404); zpotrs and zsytrs2 use normwise comparisons citing 0133/0145.
- trmm/trsm plus only dgemm/zgemm (exact once gemm is too; zgemm is backward-error tier, dgemm states no tier): dgbtrf, dgemqrt, dlarfb, dlarft, dtfsm (real); zgbtrf, zgemlqt, zgesv, zhetri_3x, zsytri2, zsytri2x, zsytri_3x, ztpmqrt, zunhr_col (complex). dlarfb, dgbtrf, dtfsm, zgesv tests carry "(tickets 0133, 0145)" normwise comparators.
- 74 more modules reach trmm/trsm together with other reordered kernels (dgemv, dnrm2, dtrmv, dsyrk, zgemv, zherk, ...): the QR/LQ/Hessenberg/eigen families (dgeqrf, dgelqf, dgehrd, dlahr2, dlaqr3/4, dorm*, zgeqrf, zunm*, zlaqr*), the Cholesky/LU drivers (dpbtrf, dposvx, zpotrf, zposv, zpbtrf, zgesvx), dsygst/dsygv, zhegst, zla_porfsx_extended / zla_gerfsx_extended (ticket 0144 bisected their one-ulp Y difference to zhemv/zgemv, not ztrsm). Those drop tolerances only when every kernel in their tree is exact.
