import { readFileSync, writeFileSync } from 'node:fs';
const D = '../../bench/audit-0133/';
const note = 'Machine shared with other benchmarking agents: interleaved processes, median of 5 (combos: 3-5), M = N = n, col-major, non-unit, alpha = 0.7 (complex 0.7+0.3i). "all" = mean per call over the side x uplo x transa combos run in one process (complex: N and T plus LUC, RLC); single-combo rows run one combo per process. Microseconds per call. Rerun: `node ' + D + '<kernel>/bench.mjs <ref|current|proto> <n> [combo|all] [alpha]`, or `node ' + D + 'common/timeall.mjs <kernel> "8 32 128 512" 5`.\n\n';
const T = {
dtrmm: { timing: `| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.505 | 0.178 | 0.206 | 0.35 | **1.16** |
| 32 | 23.0 | 4.95 | 5.51 | 0.22 | **1.11** |
| 128 | 1411 | 270 | 279 | 0.19 | **1.03** |
| 512 | 85143 | 17427 | 18042 | 0.20 | **1.035** |
| 128, α = 1 | 1412 | 272 | 274 | 0.19 | 1.007 |
| 512, α = 1 | 85352 | 17956 | 17645 | 0.21 | 0.98 |

Single combos, α = 0.7, proto/current at n = 128 / 512: LUN 1.035 / 0.99, LUT 0.99 / 0.99, RUN 1.02 / 1.036, RLT 1.04 / 0.97; at n = 256: LLN 1.00-1.04, LLT 0.99, RLN 1.006, RUT 1.01-1.18 (noisy).

Large-size cost: about 3.5% in the "all" mix with a general α, noise-level (−3% to +4%) for every single combo and for α = 1. Flagged > 2% for the mix; the likely causes, in order: the extra multiply by α per A element on the right (moved into an O(n²) workspace for order ≥ 16, which removed most of a 4-5% cost; a first version that multiplied in the loop for every case was 4-7% slower everywhere, including left cases where sa = 1, until the sa === 1 loop copy), the extra B pass for (L,N) with α ≠ 1, and the descending (negative-stride) uniform loop in (L,N,L)/(R,T,L). Small sizes (+11-16%) pay for the serial corner chain (4 dependent adds instead of a tree), the prescale/workspace passes, and the in-loop α·a below order 16.` ,
reco: `**Convert.** Every branch has the reference's per-element order with the 4x4 tile intact; bit-identical on finite data (0 of 11840 + 59200 cases), value-identical (sign of a zero only, from the reference's zero skips) with exact zeros. Large-size cost about 0-3.5%, within noise per combo; small sizes +11-16%. Effort: about a day: replace base.js's tiled part with the prototype (lint, the 15-parameter conventions, keep the ticket-0156 scans), switch \`bench/dtrmm-opt/check.mjs\` from tolerance to bit-identity, change DIFFERENCES.md to the bit-identical tier (with the sign-of-zero caveat), and regenerate any test whose tolerance can drop. Worth trying while integrating: a small-size path (n < ~16) without the tiles.` },
dtrsm: { timing: `| n | ref (v0) | current | proto | current/ref | proto/current |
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

Large-size cost: the six descending branches are at noise (0-3%; R U T 2-7%, perhaps the stride −M walk over B^T in the descending loop or the reciprocal step, not investigated). The two ascending branches cost 44-56%: a structural cost, not an implementation detail (see the Reference order section): a row's sum can only start once the row below is solved, so there is one row per pass and one load of B per multiply-add (a 4x4 tile has half a load per multiply-add). The "all" mix shows no cost at all (1.004): one process running all eight combos slows the current kernel's fast cases (its per-combo times are 15-17 ms for some combos but 25 ms mean in the mix), so the mix hides the ascending cost; the per-combo table is the one to trust.`,
reco: `**Convert with caveats.** Six of eight (side, uplo, transa) families keep the 4x4 tile and convert at noise cost. (L,T,L) and (R,N,L) can only be had at about 1.45-1.55x the current time at large n (a one-row kernel, 16 columns at a time); they are used by common callers (dpotrs lower and dgetrs transposed solve L^T X = B with (L,T,L); dtrtri lower calls (R,N,L)). Options for the main session: (a) convert all eight and accept 1.5x on those two (still 4-6x faster than the reference), (b) convert the six and keep (L,T,L)/(R,N,L) in the backward-error tier, documented per branch. Bit-identical on finite data (0 mismatches in 11840 + 59200 cases), sign of a zero only with exact zeros. Effort: 1-2 days (the row kernel needs the first-block verification kept; the prototype handles it by solving the verified first block with the 1x4 kernel).` },
ztrmm: { timing: `| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.678 | 0.444 | 0.499 | 0.65 | **1.12** |
| 32 | 33.2 | 16.2 | 17.1 | 0.49 | **1.06** |
| 128 | 2142 | 941 | 971 | 0.44 | **1.03** |
| 512 | 131004 | 59368 | 60244 | 0.45 | 1.015 |

Single combos, proto/current: n = 256: LUN 0.99, LLN 0.99, LUT 1.03, LLT 0.98, LUC 1.03, RUN 1.03, RLN 0.97, RUT 0.97, RLT 1.02, RLC 1.02; n = 128 / 512: LUN 1.00 / 0.98, RUN 1.03 / 0.96, LUC 1.03 / 0.97.

Large-size cost: 1.5% at n = 512 in the mix, noise (−4% to +3%) per combo; 3% at n = 128. Small sizes +6-12%: the always-on O(n²) α·op(A) workspace on the right (worth keeping in-loop below order 16, as in the dtrmm prototype) and the B prescale on (L,N).`,
reco: `**Convert.** All 24 branches bit-identical on finite data (0 of 21312 + 106560), value-identical with exact zeros; large-size cost within noise; the 2x2 complex tile is unchanged. Effort: about a day, same steps as dtrmm (and the same small-size tuning).` },
ztrsm: { timing: `| n | ref (v0) | current | proto | current/ref | proto/current |
|---|---|---|---|---|---|
| 8 | 0.900 | 0.742 | 0.831 | 0.82 | **1.12** |
| 32 | 36.4 | 25.5 | 25.5 | 0.70 | 1.00 |
| 128 | 2149 | 1666 | 1386 | 0.78 | 0.83 |
| 512 | 131376 | 103446 | 89549 | 0.79 | 0.87 |

Single combos, proto/current, n = 128 / 512: L L T (ascending) 1.07 / 1.035, R L N (ascending) 1.06 / 1.05, R U T 1.03 / 1.02; at n = 256: LUN 1.00, LLN 0.99, LUT 0.99, LUC 0.99, RUN 0.99, RUT 0.99, RLT 1.01, LLT 1.14 and RLN 1.19 (with the 1x2 row kernel, before widening it to 1x4).

Large-size cost: the ascending branches (L,T/C,L) and (R,N,L) 3.5-7% with the 1x4 complex row kernel (complex arithmetic has twice the flops per load, so the one-row kernel costs far less than in dtrsm); the rest at noise. The mix is 13-17% faster than current at n = 128-512 (current is only 1.3x faster than the reference here; the mix slows its tiled path); single combos are the reliable numbers. n = 8 +12%: the one-row kernel solves every row of the ascending branches, and (R,T/C) adds a final α pass.`,
reco: `**Convert.** All 24 branches bit-identical on finite data (0 of 21312 + 106560), value-identical with exact zeros. Large-size cost: noise for the descending branches, 3.5-7% for the three ascending ones, which can probably be cut by a wider (1x6 or 1x8 complex) row kernel. Effort: about a day; the complex division already goes through \`cmplx.divTo\`, which matches gfortran's ZTRSM division bit for bit (left: \`B/A(I,I)\`; right: \`ONE/A(J,J)\` then a product).` },
};
const imp = {
dtrmm: 'Direct LAPACK callers (base.js imports): 19 (dgehrd, dgelqt3, dgeqrt3, dlarfb, dlarft, dlarfb_gett, dlarzb, dlahr2, dlauum, dorm22, dpftri, dsygvx, dsygst, dsytri_3x, dtftri, dtprfb, dtrtri, dsygv, dsytri2x); 80 modules depend on it transitively.',
dtrsm: 'Direct LAPACK callers: 21 (dgbtrf, dgetrf2, dgetrs, dgetri, dgetrf, dlaorhr_col_getrfnp(2), dorhr_col, dpotrf2, dpftrf, dpotrs, dsygv, dsygvx, dsytrs2, dpbtrf, dpotrf, dsytrs_3, dsygst, dtrtri, dtfsm, dtrtrs); 45 transitively.',
ztrmm: 'Direct LAPACK callers: 21 (zgehrd, zgelqt3, zgeqrt3, zhegst, zhegv, zhetri2x, zhetri_3x, zlahr2, zlarfb_gett, zlarzb, zsytri2x, zsytri_3x, ztprfb, zhegvx, ztrtri, zunm22, zlarfb, zlarft, zlauum, zpftri, ztftri); 83 transitively.',
ztrsm: 'Direct LAPACK callers: 23 (zgbtrf, zgetrf, zgetrf2, zgetri, zhegv, zhegvx, zhetrs2, zhetrs_3, zpbtrf, zlaunhr_col_getrfnp(2), zpftrf, zpotrf2, zpotrs, zsytrs_3, zsytrs2, ztfsm, ztrtrs, zunhr_col, zgetrs, zhegst, zpotrf, ztrtri); 57 transitively.',
};
const common = `

Tests that cite ticket 0133: 162 LAPACK modules (\`grep -rl 0133 lib/lapack/*/test/\`). An import-graph walk (\`common/impact.mjs\`) over lib/*/*/lib/base.js finds which of them reach a trmm/trsm kernel:

- Only trmm/trsm among the reordered kernels (could go exact with this change alone): **zhetrs2, zpotrs, zsytrs2** (ztrsm) and **ztrtri** (ztrmm, ztrsm). zhetrs2's test.strided.js documents a tolerance because "\`ztrsm\` accumulates in a different order" (line ~404); zpotrs and zsytrs2 use normwise comparisons citing 0133/0145.
- trmm/trsm plus only dgemm/zgemm (exact once gemm is too; zgemm is backward-error tier, dgemm states no tier): dgbtrf, dgemqrt, dlarfb, dlarft, dtfsm (real); zgbtrf, zgemlqt, zgesv, zhetri_3x, zsytri2, zsytri2x, zsytri_3x, ztpmqrt, zunhr_col (complex). dlarfb, dgbtrf, dtfsm, zgesv tests carry "(tickets 0133, 0145)" normwise comparators.
- 74 more modules reach trmm/trsm together with other reordered kernels (dgemv, dnrm2, dtrmv, dsyrk, zgemv, zherk, ...): the QR/LQ/Hessenberg/eigen families (dgeqrf, dgelqf, dgehrd, dlahr2, dlaqr3/4, dorm*, zgeqrf, zunm*, zlaqr*), the Cholesky/LU drivers (dpbtrf, dposvx, zpotrf, zposv, zpbtrf, zgesvx), dsygst/dsygv, zhegst, zla_porfsx_extended / zla_gerfsx_extended (ticket 0144 bisected their one-ulp Y difference to zhemv/zgemv, not ztrsm). Those drop tolerances only when every kernel in their tree is exact.`;
for ( const k of [ 'dtrmm', 'dtrsm', 'ztrmm', 'ztrsm' ] ) {
	let s = readFileSync( D + k + '.md', 'utf8' );
	s = s.replace( 'TIMING', note + T[ k ].timing ).replace( 'RECO', T[ k ].reco ).replace( 'IMPACT', imp[ k ] + common );
	writeFileSync( D + k + '.md', s );
}
