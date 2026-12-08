# zher2k — ticket 0133 audit

Scratch: bench/audit-0133/zher2k/ (ref.mjs, proto.mjs, check.mjs, bench.mjs). Shared harness/driver: bench/audit-0133/dsyrk/common/. alpha complex, beta real; exact-mode remarks as in zherk.md (C6).

## Reference order

- **N, upper/lower**: beta pass as zherk (diagonal DBLE, imag 0). For l = 1..K in order, if A(j,l) != 0 or B(j,l) != 0: TEMP1 = alpha*conj(B(j,l)), TEMP2 = conj(alpha*A(j,l)); off-diagonal C(i,j) = (C(i,j) + A(i,l)*TEMP1) + B(i,l)*TEMP2 componentwise: re = (C.re + (aR*t1R - aI*t1I)) + (bR*t2R - bI*t2I), im likewise; diagonal C(j,j) = DBLE(C(j,j)) + DBLE(A(j,l)*TEMP1 + B(j,l)*TEMP2) = C.re + ((aR*t1R - aI*t1I) + (bR*t2R - bI*t2I)), imag 0.
- **C, upper/lower**: TEMP1 = sum conj(A(l,i))*B(l,j), TEMP2 = sum conj(B(l,i))*A(l,j), both from 0 (full complex, also on the diagonal). Off-diagonal: alpha*TEMP1 + conj(alpha)*TEMP2 (beta = 0) or (beta*C + alpha*TEMP1) + conj(alpha)*TEMP2; diagonal: DBLE(alpha*TEMP1 + conj(alpha)*TEMP2) (+ beta*DBLE(C) first), imag 0. K = 0 still forms the alpha*0 terms.

## Where the shipped kernel departs

lib/blas/zher2k/lib/base.js:

- **N, both uplo: departs**, although it is the "reference rank-1 form verbatim": the update `Cv[ic] += (aiR*temp1R) - (aiI*temp1I) + (biR*temp2R) - (biI*temp2I)` (490-491, 500, 542, 551-552) evaluates C + (((p1re_a - p1re_b) + p2re_a) - p2re_b), not (C + p1re) + p2re; same for the imaginary part and the diagonal (500, 542: reference is C + (p1re + p2re)). Pure association slip, no tiling involved; every N call with K >= 1 and alpha != 0 differs (~75% of calls have mismatching values).
- **C, both uplo: departs.** `ctrans` (49-310) fuses both terms into one accumulator per cell with alpha folded in per term (t1 = alpha*B(l,j), t2 = conj(alpha)*A(l,j), 119-132, 191-204, offdiag 261-264, diag 298-300) and stores beta*C + acc; the reference sums TEMP1 and TEMP2 separately and applies alpha / conj(alpha) at the end. Also K = 0 returns early (391).

## Oracle

**bench/zher2k-opt/variants/v0-reference.js is NOT bit-identical to gfortran on either branch**: N has the same association slip as the shipped code (v0 lines 224, 235, 299); C forms cR = (alphaR*t1R - alphaI*t1I) + (alphaR*t2R) + (alphaI*t2I) and then beta*C + cR (v0 340-356, 392-404), not (beta*C + q1) + q2. 7,226 of 13,392 cases mismatch. bench/audit-0133/zher2k/ref.mjs (straight translation, lib/mixed.js for beta*C) is bit-identical to gfortran in exact mode on every branch (0 mismatches, 66,744 calls, complex alpha including pure-imaginary).

## Prototype

bench/audit-0133/zher2k/proto.mjs (rewritten around the shipped skeleton; alpha = 0 / K = 0 block kept):

- N: `notrans()`: beta pass, diagonal first in reference order with ticket-0156 non-finite detection (fallback `reference()` with the pair skip), then a 2x2 complex tile with accumulators loaded from C; TEMP1/TEMP2 for the two columns precomputed per column block into W (8K doubles); per l c = (c + a_i*TEMP1_j) + b_i*TEMP2_j.
- C: `ctrans()`: 2x2 tile with **two** complex accumulators per cell (16 doubles: TEMP1, TEMP2), then the reference epilogue (q1 = alpha*TEMP1, q2 = conj(alpha)*TEMP2, (beta*C + q1) + q2; diagonal real part only). No per-tile temp recomputation, so it also does less arithmetic than the shipped fused tile.

Case matrix as dsyrk (13,392 cases / 66,744 calls): **0 mismatching bits in exact mode and in default mode**, 0 signed-zero differences; with Inf/NaN in A and B (exact mode): 0 mismatches.

Note: W is a module-level Float64Array that grows when needed, so a call does not allocate. Reentrancy is safe because the kernel is synchronous. Whether that pattern is acceptable in lib/ is a convention question; with a per-call allocation, small n is slower, as the timing notes say.

## Indicative timing

Interleaved processes, median of 5 rounds (the reference has 3 samples at 512), col-major, K = n, alpha = 0.7 (zher2k: 0.7-0.2i), beta = 0.3. Each sample is the median of 9 batches of at least 25 ms. Other audit agents were benchmarking at the same time. Times are in microseconds per call; "ref" is bench/zher2k-opt/variants/v0-reference.js.

```
n     uplo  trans   current_us   proto_us    ref_us   proto/current  current/ref
8     upper N            0.89       1.38       0.89          1.551        1.004
8     lower N            0.88       1.39       0.88          1.568        1.005
8     upper T            1.06       1.09       1.13          1.032        0.939
8     lower T            1.06       1.09       1.13          1.027        0.938
32    upper N           41.70      43.34      42.54          1.039        0.980
32    lower N           41.68      42.73      41.70          1.025        1.000
32    upper T           44.49      43.35      57.57          0.974        0.773
32    lower T           44.17      42.26      57.05          0.957        0.774
128   upper N         2492.85    2285.78    2490.65          0.917        1.001
128   lower N         2531.67    2278.27    2541.91          0.900        0.996
128   upper T         2691.94    2510.76    3558.48          0.933        0.756
128   lower T         2683.77    2441.52    3568.78          0.910        0.752
512   upper N       154870.00  146922.00  161910.00          0.949        0.957
512   lower N       157539.00  146455.00  155799.00          0.930        1.011
512   upper T       172847.00  157056.00  225460.00          0.909        0.767
512   lower T       172802.00  154788.00  225711.00          0.896        0.766
```

Large-size cost: none. The prototype is faster: N 0.93-0.95x at 512 and 0.90-0.92x at 128 (the shipped N is untiled), C 0.90-0.91x at 512 and 0.91-0.93x at 128 (no per-tile recomputation of the temps). Small n: N 1.03x at 32 and about 1.38x at 8 after the module-level scratch (1.23 vs 0.89 us; 1.55x in the table, before the change), from the separate beta and diagonal passes. C is at parity at 8.

Rerun one entry with `node bench/audit-0133/zher2k/bench.mjs <current|proto|ref|exact> <n> [upper|lower] [N|T]`, which prints the median in microseconds. Rerun the whole table with `node bench/audit-0133/dsyrk/common/timing.mjs zher2k 5`.

## Recommendation

**Convert.** Bit-identical on every branch and faster than the shipped kernel at n >= 128 in both modes (N gains tiling it never had; C drops the fused tile's per-tile temp recomputation). Also fix (or retire) v0-reference.js, which is not an oracle for either branch. Effort: ~1 day (new N path, rewritten C tile, tests and DIFFERENCES.md).

## Impact

Callers (3): zhetrd_he2hb, zhetrd, zhegst. zhetrd uses 'no-transpose' (departs, by association alone); zhegst both. Tests: lib/lapack/zhetrd/test/test.strided.js and lib/lapack/zhetrd_he2hb/test/test.strided.js (normwise comparators citing tickets 0133, 0145), lib/lapack/zhetrd/test/test.validate.js (blocked-path invariance only over pure-addressing layouts). zhetrd also goes through zhemv/zgemv, so its tolerances drop only when those are exact too.
