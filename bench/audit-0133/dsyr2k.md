# dsyr2k — ticket 0133 audit

Scratch: bench/audit-0133/dsyr2k/ (ref.mjs, proto.mjs, check.mjs, bench.mjs; alternatives proto-nows.mjs = no workspace, proto-4x2.mjs = 4x2 half tiles). Shared harness/driver: bench/audit-0133/dsyrk/common/.

## Reference order

Quick return and alpha = 0 as dsyrk.

- **N, upper/lower**: per column j: beta pass (0 or beta*C, skipped for beta = 1); for l = 1..K in order, if A(j,l) != 0 or B(j,l) != 0: TEMP1 = alpha*B(j,l), TEMP2 = alpha*A(j,l); C(i,j) = (C(i,j) + A(i,l)*TEMP1) + B(i,l)*TEMP2 (Fortran left-to-right). Both rank-1 terms interleaved per l, alpha per term, diagonal in the same loop.
- **T, upper/lower**: TEMP1 = sum A(l,i)*B(l,j), TEMP2 = sum B(l,i)*A(l,j), both from 0, l in order; C(i,j) = alpha*TEMP1 + alpha*TEMP2 (beta = 0) or ((beta*C(i,j)) + alpha*TEMP1) + alpha*TEMP2. K = 0 still forms alpha*0 terms.

## Where the shipped kernel departs

lib/blas/dsyr2k/lib/base.js:

- **N, both uplo: departs.** Two sequential dot-form passes (`tiled`, 48-215, called at 416-417): each cell gets C + alpha*(sum_l A(i,l)B(j,l)) and then + alpha*(sum_l B(i,l)A(j,l)); accumulators start at 0 (73, 154; fringes 112-146, 193-207), alpha applied after the sum (96-102, 177-183), and the two terms are not interleaved per l. Diagonal 397-407 likewise (C + alpha*t + alpha*t).
- **T, both uplo: value-identical.** Pass 1 gives beta*C + alpha*TEMP1, pass 2 adds alpha*TEMP2: the reference's association exactly. Only signed zeros differ: beta = 0 pre-zeroes C (356, 373) so 0 + alpha*TEMP1 replaces alpha*TEMP1, and K = 0 returns early (387).
- The ticket-0156 `reference()` fallback (248-) has the correct association.

## Oracle

**bench/dsyr2k-opt/variants/v0-reference.js is NOT bit-identical to gfortran for trans = N** (both uplo, all beta): it computes `C[ic] += (A*temp1) + (B*temp2)` (v0 lines 143, 175), i.e. C + (p1 + p2), where Fortran evaluates (C + p1) + p2. 4,121 of 13,392 cases mismatch, all in N. T is bit-identical. My straight translation bench/audit-0133/dsyr2k/ref.mjs is bit-identical on every branch (0 mismatches, 66,744 calls). v0 should be fixed (one pair of parentheses) or replaced if it stays the oracle.

## Prototype

bench/audit-0133/dsyr2k/proto.mjs:

- N routes to new `axpy2()`: one fused 4x4 tile per pass (not two passes), accumulators loaded from C, per l and column c: t1 = W[...] (= alpha*B(j+c,l)), t2 = W[...] (= alpha*A(j+c,l)), c_rc = (c_rc + a_r*t1) + b_r*t2. W (8K doubles) is filled once per 4-column block. Diagonal first in reference order with the ticket-0156 non-finite detection (falls back to the shipped `reference()`); fringe cells scalar in reference order.
- T: unchanged tiles; `tiled()` gains an overwrite flag for pass 1 when beta = 0, and K = 0 no longer returns early.

Case matrix as dsyrk (B gets its own layout; 13,392 cases / 66,744 calls): **0 mismatching bits, 0 signed-zero differences**; with Inf/NaN in A and B: 0 mismatches.

Note: W is a module-level Float64Array that grows when needed, so a call does not allocate. Reentrancy is safe because the kernel is synchronous. Whether that pattern is acceptable in lib/ is a convention question; with a per-call allocation, small n is slower, as the timing notes say.

## Indicative timing

Interleaved processes, median of 5 rounds (the reference has 3 samples at 512), col-major, K = n, alpha = 0.7 (zher2k: 0.7-0.2i), beta = 0.3. Each sample is the median of 9 batches of at least 25 ms. Other audit agents were benchmarking at the same time. Times are in microseconds per call; "ref" is bench/dsyr2k-opt/variants/v0-reference.js.

```
n     uplo  trans   current_us   proto_us    ref_us   proto/current  current/ref
8     upper N            0.58       0.71       0.69          1.225        0.833
8     lower N            0.60       0.71       0.69          1.191        0.865
8     upper T            0.58       0.58       0.77          1.001        0.750
8     lower T            0.60       0.60       0.77          1.006        0.774
32    upper N           13.38      14.71      26.22          1.100        0.510
32    lower N           13.45      14.71      26.11          1.094        0.515
32    upper T           13.43      13.40      38.26          0.998        0.351
32    lower T           13.41      13.46      38.44          1.004        0.349
128   upper N          598.13    1306.06    1431.69          2.184        0.418
128   lower N          594.77     648.41    1427.46          1.090        0.417
128   upper T          661.01     665.26    2367.89          1.006        0.279
128   lower T          587.43     587.40    2356.50          1.000        0.249
512   upper N        38169.90   38464.60   86917.00          1.008        0.439
512   lower N        38914.00   37440.40   87505.80          0.962        0.445
512   upper T        33258.30   33209.30  145380.00          0.999        0.229
512   lower T        33038.20   33076.20  145378.00          1.001        0.227
```

Large-size cost: none at 512 (0.96-1.01x; one fused pass reads C once instead of twice). **Compute-bound penalty at middle sizes: about 1.09x from n = 32 to n = 256 for N** (spot runs: 14.3 vs 13.1 us at 32, 620 vs 572 us at 128, 4.6 vs 4.2 ms at 256). This is above 2% and is the one open item: the fused exact tile does 16 loads (8 from W) and two dependent adds per accumulator per l, against two lean dot-form passes. A 4x2 half-tile split was worse (about +15%), and dropping W was worse at 512 (+13-18%). T unchanged. At n = 8 the module-level scratch brings N to parity (0.58 vs 0.58 us). The 1306 us 'upper N' entry at 128 is the same bimodal outlier as in dsyrk (lower N: 1.09x).

Rerun one entry with `node bench/audit-0133/dsyr2k/bench.mjs <current|proto|ref|exact> <n> [upper|lower] [N|T]`, which prints the median in microseconds. Rerun the whole table with `node bench/audit-0133/dsyrk/common/timing.mjs dsyr2k 5`.

## Recommendation

**Convert with caveats.** Bit-identity is cheap to get and, at large n, the fused exact tile is as fast as or faster than the two-pass kernel (it reads C once instead of twice). The caveat is a compute-bound penalty of roughly 8-12% at n = 32..256 for N (proto 14.3 vs 13.1 us at n = 32, 620 vs 572 us at 128, 4.6 vs 4.2 ms at 256 in spot runs): the fused per-l chain (two dependent adds into each of 16 accumulators, 16 loads per l including W) costs more than two lean dot passes. A 4x2 half-tile split was worse (+15%); a no-workspace version is worse at 512 (+13-18%). Worth one more round (e.g. 2x4 with column temps in registers, or software-pipelining the W loads) but acceptable per the policy since it does not persist at 512. Effort: ~1 day incl. fixing v0 and the tests.

## Impact

Callers (2): dsygst, dsytrd (dsytrd uses 'no-transpose' — the departing branch — for its trailing update). Tests: lib/lapack/dsytrd/test/test.strided.js (normwise comparator citing tickets 0133, 0145), lib/lapack/dsytrd/test/test.validate.js (blocked path invariance only over pure-addressing layouts, "dsymv/dgemv/dsyr2k reorder"; dsyr2k itself is layout-invariant here), test/harness/LEARNINGS.md (line ~1608 lists dsyr2k among kernels to check). dsytrd also depends on dsymv/dgemv, so its tolerances only drop once those are exact too.
