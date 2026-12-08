# dtrmm: ticket 0133 audit

Scratch: `bench/audit-0133/dtrmm/` (prototype `proto.js`, bench `bench.mjs`, gfortran driver `fort`); shared harness in `../common/` (`harness.mjs`, `check.mjs`, `benchlib.mjs`, `timeall.mjs`, `drv_real.F90`).

## Reference order

`b` = original B, `a` = A, products are commutative so only the association and the order of the additions matter. In every branch the diagonal term is the first term of the running sum; there is no partial accumulator.

| branch | B(i,j) final value, left to right |
|---|---|
| L N U | `(α·b_i)·a_ii` then `+ (α·b_k)·a_ik` for k = i+1 … M (near → far). Unit: start `α·b_i`. Skip when `b_k = 0`. |
| L N L | `(α·b_i)·a_ii` then `+ (α·b_k)·a_ik` for k = i−1 … 1 (near → far). |
| L T U | `TEMP = b_i·a_ii`, `+ a_ki·b_k` for k = 1 … i−1 (far → near), then `α·TEMP`. No skips. |
| L T L | `TEMP = b_i·a_ii`, `+ a_ki·b_k` for k = i+1 … M (near → far), then `α·TEMP`. |
| R N U | `(α·a_jj)·b_ij` then `+ (α·a_kj)·b_ik` for k = 1 … j−1 (far → near). Unit: `α·b_ij`. Skip when `a_kj = 0`. |
| R N L | `(α·a_jj)·b_ij` then `+ (α·a_kj)·b_ik` for k = j+1 … N (near → far). |
| R T U | `(α·a_jj)·b_ij` (skipped when it is 1) then `+ (α·a_jk)·b_ik` for k = j+1 … N (near → far). |
| R T L | same, k = j−1 … 1 (near → far). |

α = 0: B := 0. So α goes in three different places: on B per term (left, N), at the end (left, T), on A per term (right).

In the kernel's folded problem (X := α·T·X, T upper or lower): effective upper always sums l = i+1, i+2, … (ascending); effective lower sums ascending (l = 0 … i−1) for (L,T) and (R,N) and descending (l = i−1 … 0) for (L,N) and (R,T).

## Where the shipped kernel departs

`lib/blas/dtrmm/lib/base.js` (finite path; the `referenceOrder` fallback at 200-375 is the oracle and exact):

- All branches, 4x4 tiles and 4x1 edge columns: the accumulators start at 0 (547-550, 603, 687-690, 743), the uniform part is summed first (561-570, 609-614, 701-710, 749-754), and the corner is added as one grouped expression `c += (d·b + t·b + …)` (573-588, 615-618, 713-728, 755-758). The reference starts from the diagonal term and adds one term at a time.
- All branches: α is applied once at the end (591-597, 619, 635, 652, 731-737, 759). That is the reference's association only for (L,T); for (L,N) it applies α to B per term, and for the right side to A per term.
- Effective-lower (L,N,L) and (R,T,L): the reference sums descending; the kernel always ascending (701, 647).
- The only bit-identical part: the remainder rows (624-636, 641-653: diagonal first, ascending, α at the end) in the (L,T,U) and (L,T,L) branches, and the trivial rows that have 0 or 1 term. Measured with M = 11: L T U rows 0,1,8,9,10 identical; L T L rows 8-10; every other branch 0 rows.
- Against gfortran: 8158 of 11840 cases differ (each of the 16 branches about 480-540 of 740; the rest are α = 0 or sizes too small to reorder).

## Oracle

`bench/dtrmm-opt/variants/v0-reference.js` is bit-identical to gfortran (`-O2 -ffp-contract=off -march=armv8-a`, reference `dtrmm.f`) on all 16 side × uplo × transa × diag branches: 11840 col-major cases (2 seeds × 16 branches × α ∈ {0, 1, −1, 0.5, 0.7364…} × 74 (M,N) pairs: 0..33 square and M ≠ N, plus 64, 129, (1,129), (129,3)), 0 mismatches; and in 5 layouts (col, padded col with offset, row-major, negative strides, non-unit strides) 59200 cases, 0 mismatches. Data: mixed magnitudes 2^±12 (A) and 2^±20 (B), unread triangle and unit diagonal NaN.

## Prototype

`bench/audit-0133/dtrmm/proto.js` (base.js lines 1-510 unchanged, so the non-finite scans and fallback stay; the tiled part rewritten). It keeps the 4x4 register tile, the effective-stride folding and the in-place top-down/bottom-up traversal. Changes:

1. Accumulators start at the diagonal term (`d·b`) and add the corner terms one at a time, before the uniform loop (effective upper; effective lower descending) or after it (effective lower ascending).
2. Effective lower, descending branches (L,N,L), (R,T,L): the uniform loop walks l = i0−1 … 0 (negative steps on A and B).
3. α in the reference's place: (L,N) prescales B by α in place (one O(MN) pass, skipped for α = 1; `α·b` has the same bits as the reference's TEMP); (L,T) multiplies at the end; right side multiplies A per term: for order ≥ 16 into a module-level workspace `WS = α·T` (O(n²) pass, contiguous column-major, then read like A), below 16 in the loop. The unit diagonal coefficient is α on the right, 1 elsewhere. The uniform loop has an `sa === 1` copy without the multiply.

Results (`node common/check.mjs dtrmm dtrmm/proto.js`): 0 mismatches against gfortran in 11840 col-major cases; 0 against v0 in 59200 layout cases (full B storage bits compared, so stray writes count; A checked unmodified). With 15% exact ±0 entries and 15% small integers in A and B (`ZEROS=1`): 1516/11840 cases differ from gfortran, all of them only in the sign of a zero result (0 cases with a nonzero difference). These come from the reference's per-term zero skips (`IF (B(K,J).NE.ZERO)`, `IF (A(K,J).NE.ZERO)`), which a tiled kernel does not have; the result is value-identical, not bit-identical, on data with exact zeros.

## Indicative timing

Machine shared with other benchmarking agents: interleaved processes, median of 5 (combos: 3-5), M = N = n, col-major, non-unit, alpha = 0.7 (complex 0.7+0.3i). "all" = mean per call over the side x uplo x transa combos run in one process (complex: N and T plus LUC, RLC); single-combo rows run one combo per process. Microseconds per call. Rerun: `node bench/audit-0133/<kernel>/bench.mjs <ref|current|proto> <n> [combo|all] [alpha]`, or `node bench/audit-0133/common/timeall.mjs <kernel> "8 32 128 512" 5`.

| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.505 | 0.178 | 0.206 | 0.35 | **1.16** |
| 32 | 23.0 | 4.95 | 5.51 | 0.22 | **1.11** |
| 128 | 1411 | 270 | 279 | 0.19 | **1.03** |
| 512 | 85143 | 17427 | 18042 | 0.20 | **1.035** |
| 128, α = 1 | 1412 | 272 | 274 | 0.19 | 1.007 |
| 512, α = 1 | 85352 | 17956 | 17645 | 0.21 | 0.98 |

Single combos, α = 0.7, proto/current at n = 128 / 512: LUN 1.035 / 0.99, LUT 0.99 / 0.99, RUN 1.02 / 1.036, RLT 1.04 / 0.97; at n = 256: LLN 1.00-1.04, LLT 0.99, RLN 1.006, RUT 1.01-1.18 (noisy).

Large-size cost: about 3.5% in the "all" mix with a general α, noise-level (−3% to +4%) for every single combo and for α = 1. Flagged > 2% for the mix; the likely causes, in order: the extra multiply by α per A element on the right (moved into an O(n²) workspace for order ≥ 16, which removed most of a 4-5% cost; a first version that multiplied in the loop for every case was 4-7% slower everywhere, including left cases where sa = 1, until the sa === 1 loop copy), the extra B pass for (L,N) with α ≠ 1, and the descending (negative-stride) uniform loop in (L,N,L)/(R,T,L). Small sizes (+11-16%) pay for the serial corner chain (4 dependent adds instead of a tree), the prescale/workspace passes, and the in-loop α·a below order 16.

## Recommendation

**Convert.** Every branch has the reference's per-element order with the 4x4 tile intact; bit-identical on finite data (0 of 11840 + 59200 cases), value-identical (sign of a zero only, from the reference's zero skips) with exact zeros. Large-size cost about 0-3.5%, within noise per combo; small sizes +11-16%. Effort: about a day: replace base.js's tiled part with the prototype (lint, the 15-parameter conventions, keep the ticket-0156 scans), switch `bench/dtrmm-opt/check.mjs` from tolerance to bit-identity, change DIFFERENCES.md to the bit-identical tier (with the sign-of-zero caveat), and regenerate any test whose tolerance can drop. Worth trying while integrating: a small-size path (n < ~16) without the tiles.

## Impact

Direct LAPACK callers (base.js imports): 19 (dgehrd, dgelqt3, dgeqrt3, dlarfb, dlarft, dlarfb_gett, dlarzb, dlahr2, dlauum, dorm22, dpftri, dsygvx, dsygst, dsytri_3x, dtftri, dtprfb, dtrtri, dsygv, dsytri2x); 80 modules depend on it transitively.

Tests that cite ticket 0133: 162 LAPACK modules (`grep -rl 0133 lib/lapack/*/test/`). An import-graph walk (`common/impact.mjs`) over lib/*/*/lib/base.js finds which of them reach a trmm/trsm kernel:

- Only trmm/trsm among the reordered kernels (could go exact with this change alone): **zhetrs2, zpotrs, zsytrs2** (ztrsm) and **ztrtri** (ztrmm, ztrsm). zhetrs2's test.strided.js documents a tolerance because "`ztrsm` accumulates in a different order" (line ~404); zpotrs and zsytrs2 use normwise comparisons citing 0133/0145.
- trmm/trsm plus only dgemm/zgemm (exact once gemm is too; zgemm is backward-error tier, dgemm states no tier): dgbtrf, dgemqrt, dlarfb, dlarft, dtfsm (real); zgbtrf, zgemlqt, zgesv, zhetri_3x, zsytri2, zsytri2x, zsytri_3x, ztpmqrt, zunhr_col (complex). dlarfb, dgbtrf, dtfsm, zgesv tests carry "(tickets 0133, 0145)" normwise comparators.
- 74 more modules reach trmm/trsm together with other reordered kernels (dgemv, dnrm2, dtrmv, dsyrk, zgemv, zherk, ...): the QR/LQ/Hessenberg/eigen families (dgeqrf, dgelqf, dgehrd, dlahr2, dlaqr3/4, dorm*, zgeqrf, zunm*, zlaqr*), the Cholesky/LU drivers (dpbtrf, dposvx, zpotrf, zposv, zpbtrf, zgesvx), dsygst/dsygv, zhegst, zla_porfsx_extended / zla_gerfsx_extended (ticket 0144 bisected their one-ulp Y difference to zhemv/zgemv, not ztrsm). Those drop tolerances only when every kernel in their tree is exact.
