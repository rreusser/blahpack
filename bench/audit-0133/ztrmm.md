# ztrmm: ticket 0133 audit

Scratch: `bench/audit-0133/ztrmm/` (prototype `proto.js`, bench `bench.mjs`, gfortran driver `fort` built from `../common/drv_cplx.F90`); shared harness in `../common/`.

## Reference order

Same structure as dtrmm, with complex operations. gfortran (`-O2 -ffp-contract=off -march=armv8-a`, `-fcx-fortran-rules`) multiplies `(p,q)·(r,s)` as `(p·r − q·s, p·s + q·r)`; the product is commutative bit for bit, so only the order of the complex additions and where α sits matter. `op` = A or conj(A).

| branch | B(i,j), left to right |
|---|---|
| L N U | `(α·b_i)·a_ii`, then `+ (α·b_k)·a_ik`, k = i+1 … M (near → far). Unit: `α·b_i`. Skip when `b_k = (0,0)`. |
| L N L | same, k = i−1 … 1. |
| L T/C U | `TEMP = b_i·op(a_ii)`, `+ op(a_ki)·b_k`, k = 1 … i−1 (far → near), `α·TEMP`. Unit: `TEMP = b_i`. |
| L T/C L | same, k = i+1 … M (near → far). |
| R N U | `(α·a_jj)·b_ij`, `+ (α·a_kj)·b_ik`, k = 1 … j−1 (far → near). Unit: `α·b_ij`. Skip when `a_kj = (0,0)`. |
| R N L | same, k = j+1 … N (near → far). |
| R T/C U | `(α·op(a_jj))·b_ij` (skipped when it is (1,0)), `+ (α·op(a_jk))·b_ik`, k = j+1 … N (near → far). |
| R T/C L | same, k = j−1 … 1. |

## Where the shipped kernel departs

`lib/blas/ztrmm/lib/base.js` (finite path; `referenceOrder` at 41-414 is exact):

- All branches, 2x2 complex tile and 2x1 edge: accumulators start at 0 (716-717, 759, 863, 906), the uniform part is summed first (724-735, 763-771, 871-882, 910-917), then the corner is added as a chain of real products, `c00r += d0r·b00r − d0i·b00i + t01r·b10r − t01i·b10i` (738-745, 772-775, 885-892, 919-922), which is neither the reference's order nor its complex association (the reference adds each complex product as a unit).
- All branches: α multiplies at the end (748-752, 895-899, and the remainder rows). Correct only for (L,T/C).
- Effective-lower descending branches (L,N,L), (R,T/C,L): summed ascending.
- Unit diagonal: multiplies by `(1,0)` (702-706, 849-853) instead of skipping it: sign of a zero only.
- Bit-identical: the remainder row (780-806, 809-840: diagonal first, ascending, α last) in the (L,T/C,U/L) branches, plus rows with ≤ 1 term. Measured with M = 11: L T/C U rows 0 and 10, L T/C L rows 9-10; every other branch none.
- Against gfortran: 16143 of 21312 cases differ.

## Oracle

`bench/ztrmm-opt/variants/v0-reference.js` is bit-identical to gfortran on all 24 branches (side × uplo × {N,T,C} × diag): 21312 col-major cases (2 seeds × 24 × α ∈ {0, (1,0), (−1,0), (0.5,0), (0.736…,−1.319…), (0,1)} × 74 sizes), 0 mismatches; 106560 cases over 5 layouts, 0 mismatches.

## Prototype

`bench/audit-0133/ztrmm/proto.js` (base.js up to the tiled part unchanged except `Av`, `oA`, `conjSign` made reassignable). Keeps the 2x2 complex tile, the folding and the traversal. Changes, as in dtrmm:

1. Accumulators start at the diagonal term; the one corner term is added before (effective upper, effective-lower descending) or after (effective-lower ascending) the uniform loop; descending branches walk the uniform part l = i0−1 … 0.
2. α: (L,N) prescales B by α (always: the reference forms `ALPHA*B(K,J)` for every nonzero entry); (L,T/C) multiplies at the end; the right side builds a workspace `WS = α·op(T)` (O(n²), every size), read with unit conjugation sign. Unit diagonal: copied (left) or `α·b` (right), never `(1,0)·b`.
3. The 2x1 edge column is folded into the tile loop (`two` flag).

Results: 0 mismatches against gfortran in 21312 col-major cases, 0 against v0 in 106560 layout cases. With exact zeros (`ZEROS=1`): 1194 cases differ, all only in the sign of a zero result (zero skips).

## Indicative timing

Machine shared with other benchmarking agents: interleaved processes, median of 5 (combos: 3-5), M = N = n, col-major, non-unit, alpha = 0.7 (complex 0.7+0.3i). "all" = mean per call over the side x uplo x transa combos run in one process (complex: N and T plus LUC, RLC); single-combo rows run one combo per process. Microseconds per call. Rerun: `node bench/audit-0133/<kernel>/bench.mjs <ref|current|proto> <n> [combo|all] [alpha]`, or `node bench/audit-0133/common/timeall.mjs <kernel> "8 32 128 512" 5`.

| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.678 | 0.444 | 0.499 | 0.65 | **1.12** |
| 32 | 33.2 | 16.2 | 17.1 | 0.49 | **1.06** |
| 128 | 2142 | 941 | 971 | 0.44 | **1.03** |
| 512 | 131004 | 59368 | 60244 | 0.45 | 1.015 |

Single combos, proto/current: n = 256: LUN 0.99, LLN 0.99, LUT 1.03, LLT 0.98, LUC 1.03, RUN 1.03, RLN 0.97, RUT 0.97, RLT 1.02, RLC 1.02; n = 128 / 512: LUN 1.00 / 0.98, RUN 1.03 / 0.96, LUC 1.03 / 0.97.

Large-size cost: 1.5% at n = 512 in the mix, noise (−4% to +3%) per combo; 3% at n = 128. Small sizes +6-12%: the always-on O(n²) α·op(A) workspace on the right (worth keeping in-loop below order 16, as in the dtrmm prototype) and the B prescale on (L,N).

## Recommendation

**Convert.** All 24 branches bit-identical on finite data (0 of 21312 + 106560), value-identical with exact zeros; large-size cost within noise; the 2x2 complex tile is unchanged. Effort: about a day, same steps as dtrmm (and the same small-size tuning).

## Impact

Direct LAPACK callers: 21 (zgehrd, zgelqt3, zgeqrt3, zhegst, zhegv, zhetri2x, zhetri_3x, zlahr2, zlarfb_gett, zlarzb, zsytri2x, zsytri_3x, ztprfb, zhegvx, ztrtri, zunm22, zlarfb, zlarft, zlauum, zpftri, ztftri); 83 transitively.

Tests that cite ticket 0133: 162 LAPACK modules (`grep -rl 0133 lib/lapack/*/test/`). An import-graph walk (`common/impact.mjs`) over lib/*/*/lib/base.js finds which of them reach a trmm/trsm kernel:

- Only trmm/trsm among the reordered kernels (could go exact with this change alone): **zhetrs2, zpotrs, zsytrs2** (ztrsm) and **ztrtri** (ztrmm, ztrsm). zhetrs2's test.strided.js documents a tolerance because "`ztrsm` accumulates in a different order" (line ~404); zpotrs and zsytrs2 use normwise comparisons citing 0133/0145.
- trmm/trsm plus only dgemm/zgemm (exact once gemm is too; zgemm is backward-error tier, dgemm states no tier): dgbtrf, dgemqrt, dlarfb, dlarft, dtfsm (real); zgbtrf, zgemlqt, zgesv, zhetri_3x, zsytri2, zsytri2x, zsytri_3x, ztpmqrt, zunhr_col (complex). dlarfb, dgbtrf, dtfsm, zgesv tests carry "(tickets 0133, 0145)" normwise comparators.
- 74 more modules reach trmm/trsm together with other reordered kernels (dgemv, dnrm2, dtrmv, dsyrk, zgemv, zherk, ...): the QR/LQ/Hessenberg/eigen families (dgeqrf, dgelqf, dgehrd, dlahr2, dlaqr3/4, dorm*, zgeqrf, zunm*, zlaqr*), the Cholesky/LU drivers (dpbtrf, dposvx, zpotrf, zposv, zpbtrf, zgesvx), dsygst/dsygv, zhegst, zla_porfsx_extended / zla_gerfsx_extended (ticket 0144 bisected their one-ulp Y difference to zhemv/zgemv, not ztrsm). Those drop tolerances only when every kernel in their tree is exact.
