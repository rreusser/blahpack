# dtrsm: ticket 0133 audit

Scratch: `bench/audit-0133/dtrsm/` (prototype `proto.js`, earlier steps `proto-1x4.js`, `proto-1x8.js`; bench `bench.mjs`; gfortran driver `fort`); shared harness in `../common/`.

## Reference order

x = solved value; every branch keeps one running value per element (no partial accumulator), subtracting one product at a time.

| branch | x(i,j), left to right |
|---|---|
| L N U | `α·b_i` (prescale, skipped when α = 1), then `− x_k·a_ik` for k = M … i+1 (far → near), then `/ a_ii` (division). Skip a column update when `x_k = 0` (the division sits inside the skip). |
| L N L | same, k = 1 … i−1 (far → near), `/ a_ii`. |
| L T U | `TEMP = α·b_i` (always), `− a_ki·x_k` for k = 1 … i−1 (far → near), `/ a_ii`. |
| L T L | `TEMP = α·b_i`, `− a_ki·x_k` for k = i+1 … M (**near → far**), `/ a_ii`. |
| R N U | `α·b_ij` (if α ≠ 1), `− a_kj·x_ik` for k = 1 … j−1 (far → near), then `(1/a_jj)·` (**reciprocal multiply**, TEMP = ONE/A(J,J)). Skip when `a_kj = 0`. |
| R N L | same, k = j+1 … N (**near → far**), `(1/a_jj)·`. |
| R T U | `y_j = (1/a_jj)·(b_ij − a_jk·y_ik …)`, k = N … j+1 (far → near), from the **unscaled** b; the updates use the unscaled y; α is applied last (`x = α·y`, if α ≠ 1). |
| R T L | same, k = 1 … j−1 (far → near). |

α = 0: B := 0. In the kernel's folded problem (index-reversed into an upper backward substitution) the reduction runs descending (far → near: the natural blocked order) in six branches and ascending (near → far) in (L,T,L) and (R,N,L). Near → far is the reverse of the solve order: the first term of row i's sum needs x_{i+1}, the value solved just before x_i, so row i's whole reduction can only start after every other row below it is solved. Within a column no two rows can share a pass; only columns run in parallel.

## Where the shipped kernel departs

`lib/blas/dtrsm/lib/base.js` (finite path; `referenceOrder` at 252-504 is the oracle and exact):

- 4x4 tile, all branches: the update is accumulated from 0 (625-628) over l = i0+4 … MM−1 ascending (640-649), then subtracted as one partial sum, `x = α·b − c − u01·x1 − u02·x2 − …` (668-707): association `(α·b − Σ) − …` instead of `((α·b − t1) − t2) − …`; the corner terms in ascending order. Both the order (ascending, against the reference's far → near in 6 branches) and the association differ.
- Right side: the diagonal is applied by division (`x /= d`, 669 etc., 732, 762) where the reference multiplies by `ONE/A(J,J)`.
- (R,T): α multiplies B at the start (`alpha * B`, 668, 715, 758) where the reference solves with the unscaled B and multiplies by α last.
- Bit-identical parts: the scalar remainder rows (712-742) and remainder columns (755-770: α·b, ascending, divide) match (L,T,L) exactly; with a unit diagonal they also match (R,N,L). Measured with M = 11: L T L rows 7-10 identical, L N U rows 9-10 and L·U/L·L rows 0-1 (0 or 1 term), right side 0 columns.
- Against gfortran: 8203 of 11840 cases differ (416-563 per branch of 740).

## Oracle

`bench/dtrsm-opt/variants/v0-reference.js` is bit-identical to gfortran on all 16 branches: 11840 col-major cases (2 seeds × 16 × α ∈ {0, 1, −1, 0.5, 0.7364…} × 74 sizes, 0..33 square and M ≠ N, 64, 129), 0 mismatches; 59200 cases over 5 layouts, 0 mismatches. A: diagonal ±[1,2), strict triangle mixed magnitudes ≤ 1/K; B: 2^±20 mixed magnitudes; none overflowed.

## Prototype

`bench/audit-0133/dtrsm/proto.js` (base.js 1-617 unchanged: scans, saved first block, fallback). Changes in the tiled part:

1. Descending branches (six): the 4x4 tile is kept. Accumulators start at `sb·b` (sb = α, or 1 for (R,T)); the uniform loop runs l = MM−1 down to i0+4 subtracting into them; the corner subtracts the far column first (`c1 −= u13·x3; c1 −= u12·x2`), then divides (left) or multiplies by `r = 1/d` (right).
2. Ascending branches (L,T,L) and (R,N,L): one row at a time, l = i+1 … MM−1, over 16 columns at once (1x16 register kernel; 1x8, 1x4 and one column for the rest, and 1x4 for the first, verified, block).
3. (R,T): B is solved unscaled; a final O(MN) pass multiplies by α (if α ≠ 1).

Results: 0 mismatches against gfortran in 11840 col-major cases, 0 against v0 in 59200 layout cases. With exact zeros in A and B (`ZEROS=1`): 1205 cases differ, all only in the sign of a zero result (0 nonzero differences), from the reference's zero skips.

## Indicative timing

Machine shared with other benchmarking agents: interleaved processes, median of 5 (combos: 3-5), M = N = n, col-major, non-unit, alpha = 0.7 (complex 0.7+0.3i). "all" = mean per call over the side x uplo x transa combos run in one process (complex: N and T plus LUC, RLC); single-combo rows run one combo per process. Microseconds per call. Rerun: `node bench/audit-0133/<kernel>/bench.mjs <ref|current|proto> <n> [combo|all] [alpha]`, or `node bench/audit-0133/common/timeall.mjs <kernel> "8 32 128 512" 5`.

| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.549 | 0.253 | 0.250 | 0.46 | 0.99 |
| 32 | 24.2 | 7.97 | 7.90 | 0.33 | 0.99 |
| 128 | 1459 | 412 | 410 | 0.28 | 0.99 |
| 512 | 88239 | 25177 | 25272 | 0.29 | 1.004 |
| 128, α = 1 | 1457 | 413 | 407 | 0.28 | 0.99 |
| 512, α = 1 | 88424 | 25350 | 25014 | 0.29 | 0.99 |

Single combos (one combo per process), proto/current, n = 128 / 512:

| combo | order | n = 128 | n = 512 |
|---|---|---|---|
| L U N | descending | 0.975 | 1.005 |
| L L N | descending | | 1.005 |
| L U T | descending | | 1.002 |
| **L L T** | ascending (row kernel) | **1.55** | **1.56** |
| R U N | descending | | 0.986 |
| **R L N** | ascending (row kernel) | **1.50** | **1.44** |
| R U T | descending | 1.02 | **1.07** |
| R L T | descending | | 1.03 |

Ascending, with a one-row 1x4 kernel: 1.9-2.0x current; 1x8: 1.45-1.55x; 1x16 (in the prototype): 1.44-1.56x. Still 4.4x faster than the reference at n = 512 (L L T: ref 107 ms, proto 24 ms).

Large-size cost: the six descending branches are at noise (0-3%; R U T 2-7%, perhaps the stride −M walk over B^T in the descending loop or the reciprocal step, not investigated). The two ascending branches cost 44-56%: a structural cost, not an implementation detail (see the Reference order section): a row's sum can only start once the row below is solved, so there is one row per pass and one load of B per multiply-add (a 4x4 tile has half a load per multiply-add). The "all" mix shows no cost at all (1.004): one process running all eight combos slows the current kernel's fast cases (its per-combo times are 15-17 ms for some combos but 25 ms mean in the mix), so the mix hides the ascending cost; the per-combo table is the one to trust.

## Recommendation

**Convert with caveats.** Six of eight (side, uplo, transa) families keep the 4x4 tile and convert at noise cost. (L,T,L) and (R,N,L) can only be had at about 1.45-1.55x the current time at large n (a one-row kernel, 16 columns at a time); they are used by common callers (dpotrs lower and dgetrs transposed solve L^T X = B with (L,T,L); dtrtri lower calls (R,N,L)). Options for the main session: (a) convert all eight and accept 1.5x on those two (still 4-6x faster than the reference), (b) convert the six and keep (L,T,L)/(R,N,L) in the backward-error tier, documented per branch. Bit-identical on finite data (0 mismatches in 11840 + 59200 cases), sign of a zero only with exact zeros. Effort: 1-2 days (the row kernel needs the first-block verification kept; the prototype handles it by solving the verified first block with the 1x4 kernel).

## Impact

Direct LAPACK callers: 21 (dgbtrf, dgetrf2, dgetrs, dgetri, dgetrf, dlaorhr_col_getrfnp(2), dorhr_col, dpotrf2, dpftrf, dpotrs, dsygv, dsygvx, dsytrs2, dpbtrf, dpotrf, dsytrs_3, dsygst, dtrtri, dtfsm, dtrtrs); 45 transitively.

Tests that cite ticket 0133: 162 LAPACK modules (`grep -rl 0133 lib/lapack/*/test/`). An import-graph walk (`common/impact.mjs`) over lib/*/*/lib/base.js finds which of them reach a trmm/trsm kernel:

- Only trmm/trsm among the reordered kernels (could go exact with this change alone): **zhetrs2, zpotrs, zsytrs2** (ztrsm) and **ztrtri** (ztrmm, ztrsm). zhetrs2's test.strided.js documents a tolerance because "`ztrsm` accumulates in a different order" (line ~404); zpotrs and zsytrs2 use normwise comparisons citing 0133/0145.
- trmm/trsm plus only dgemm/zgemm (exact once gemm is too; zgemm is backward-error tier, dgemm states no tier): dgbtrf, dgemqrt, dlarfb, dlarft, dtfsm (real); zgbtrf, zgemlqt, zgesv, zhetri_3x, zsytri2, zsytri2x, zsytri_3x, ztpmqrt, zunhr_col (complex). dlarfb, dgbtrf, dtfsm, zgesv tests carry "(tickets 0133, 0145)" normwise comparators.
- 74 more modules reach trmm/trsm together with other reordered kernels (dgemv, dnrm2, dtrmv, dsyrk, zgemv, zherk, ...): the QR/LQ/Hessenberg/eigen families (dgeqrf, dgelqf, dgehrd, dlahr2, dlaqr3/4, dorm*, zgeqrf, zunm*, zlaqr*), the Cholesky/LU drivers (dpbtrf, dposvx, zpotrf, zposv, zpbtrf, zgesvx), dsygst/dsygv, zhegst, zla_porfsx_extended / zla_gerfsx_extended (ticket 0144 bisected their one-ulp Y difference to zhemv/zgemv, not ztrsm). Those drop tolerances only when every kernel in their tree is exact.
