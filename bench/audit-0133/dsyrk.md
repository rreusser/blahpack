# dsyrk — ticket 0133 audit

Scratch: bench/audit-0133/dsyrk/ (ref.mjs, proto.mjs, check.mjs, bench.mjs; shared harness + Fortran driver in bench/audit-0133/dsyrk/common/).

## Reference order

Quick return: N = 0, or (alpha = 0 or K = 0) and beta = 1. alpha = 0: C = 0 (beta = 0) or beta*C on the triangle, return.

- **N (no-transpose), upper/lower** (identical per element): per column j: C(i,j) = 0 (beta = 0) or beta*C(i,j) (beta != 1); then for l = 1..K in order, if A(j,l) != 0: TEMP = alpha*A(j,l); C(i,j) = C(i,j) + TEMP*A(i,l). Axpy form, C is the running accumulator, alpha applied per term (inside TEMP), diagonal included in the same loop. K = 0: only the beta pass.
- **T (transpose), upper/lower**: TEMP = 0; TEMP = TEMP + A(l,i)*A(l,j), l = 1..K in order (dot form from zero, no skip); C(i,j) = alpha*TEMP (beta = 0) or alpha*TEMP + beta*C(i,j). K = 0 with alpha != 0 still runs this: C = alpha*0 (+ beta*C).

## Where the shipped kernel departs

lib/blas/dsyrk/lib/base.js (finite data):

- **N, both uplo: departs.** Uses the dot form for every cell: accumulators start at 0 (tiles 208-226, 287-305; fringes/remainders 243-248, 257-262, 276-281, 322-327, 336-341; diagonal 182-190) and add C at the end as C + alpha*sum (230-236, 309-315, 248, 262, ...). The reference is ((beta*C + (alpha*a_j1)*a_i1) + (alpha*a_j2)*a_i2) + ...: three causes, (1) C added at the end instead of being the accumulator, (2) alpha applied once to the sum instead of per term, (3) the diagonal uses alpha*sum(a*a). ~40-70% of cells differ in the last bits (harness: 15,942 of 26,698 alpha != 0 N calls had a mismatching value).
- **T, both uplo: value-identical, not bit-identical.** Tiles/fringes/diagonal sum from 0 in l order and finish C = (beta*C) + alpha*t, which equals the reference's alpha*t + beta*C. Two signed-zero departures: beta = 0 zeroes C first (137-161) then adds, so a -0 result (alpha*t = -0) comes out +0 (reference stores alpha*TEMP); K = 0 returns after the beta pass (172-174) where the reference forms alpha*0 (+beta*C) — signed zero for finite alpha, and 0 instead of NaN for a non-finite alpha.
- alpha = 0 / beta passes: identical.

## Oracle

bench/dsyrk-opt/variants/v0-reference.js is bit-identical to gfortran (-O2 -ffp-contract=off -march=armv8-a, driver bench/audit-0133/dsyrk/common/driver.f90, binary stream I/O, full 64-bit compare) on every branch: 13,392 cases, 66,744 calls (5 layouts each), 0 mismatching bits, including signed zeros. My straight translation bench/audit-0133/dsyrk/ref.mjs also: 0 mismatches.

## Prototype

bench/audit-0133/dsyrk/proto.mjs (copy of base.js; changes only):

- N routes to a new `axpy()` (same 4x4 register tile and diagonal-straddling fringes): tile accumulators are loaded from C (after the beta pass) and updated c += (alpha*A(j,l))*A(i,l) for l in order, then stored. alpha*A(j..j+3,l) is precomputed once per 4-column block into a 4K-double workspace W (the same values the reference's TEMP takes), so the inner loop has no extra multiplies. Diagonal first in the same order; a non-finite diagonal still routes to the existing `reference()` skip path (ticket 0156 detection preserved, now including the input C(j,j)). Fringe cells are scalar reference-order loops.
- T keeps the shipped dot-form tile; only the epilogue changes: with beta = 0 it stores alpha*t instead of 0 + alpha*t (beta pass skipped), and K = 0 no longer returns early.

Bit-identity vs gfortran (bench/audit-0133/dsyrk/check.mjs): every branch (U/L x N/T x beta {0,1,x} x alpha {0,x}), N = 0..33, 64, 129, K in {0,1,2,3,4,5,7,17,33} (64/129: K in {1,17,64}), alpha/beta from {0, 1, -1, 0.5, 0.7368, 0.3141, ...} (all 25 pairs for N <= 9), data modes uniform / mixed magnitudes 2^±30 / cancellation (multiples of 1/7 plus 2^-40 noise) / 15% exact zeros, 5 layouts per case for A and C independently (col-major, row-major+offset, stride-2 padded ld, negative strides, mixed-sign non-unit strides), NaN-poisoned padding, full C (opposite triangle) compared: **13,392 cases / 66,744 calls, 0 mismatching bits, 0 signed-zero differences.** With 3% Inf/-Inf/NaN sprinkled into A (NONFINITE=1): also 0 mismatches (NaN compared as NaN).

Note: W is a module-level Float64Array that grows when needed, so a call does not allocate. Reentrancy is safe because the kernel is synchronous. Whether that pattern is acceptable in lib/ is a convention question; with a per-call allocation, small n is slower, as the timing notes say.

## Indicative timing

Interleaved processes, median of 5 rounds (the reference has 3 samples at 512), col-major, K = n, alpha = 0.7 (zher2k: 0.7-0.2i), beta = 0.3. Each sample is the median of 9 batches of at least 25 ms. Other audit agents were benchmarking at the same time. Times are in microseconds per call; "ref" is bench/dsyrk-opt/variants/v0-reference.js.

```
n     uplo  trans   current_us   proto_us    ref_us   proto/current  current/ref
8     upper N            0.30       0.48       0.50          1.630        0.592
8     lower N            0.31       0.49       0.52          1.592        0.593
8     upper T            0.30       0.30       0.48          0.997        0.621
8     lower T            0.30       0.31       0.48          1.020        0.632
32    upper N            6.68       7.46      19.53          1.116        0.342
32    lower N            6.63       7.45      19.65          1.123        0.338
32    upper T            6.69       6.64      22.59          0.993        0.296
32    lower T            6.64       6.67      22.61          1.005        0.294
128   upper N          785.74     293.18    1086.97          0.373        0.723
128   lower N          290.27     298.06    1088.06          1.027        0.267
128   upper T          783.62     796.16    1378.41          1.016        0.568
128   lower T          289.55     283.26    1383.20          0.978        0.209
512   upper N        18819.40   16850.10   67573.00          0.895        0.279
512   lower N        18579.90   16891.20   65848.00          0.909        0.282
512   upper T        15980.00   15925.90   85439.60          0.997        0.187
512   lower T        15855.70   15841.50   85699.70          0.999        0.185
```

Large-size cost: none. N is 0.89-0.91x at 512 (one tile pass that reads C once) and 0.97-1.03x at 128; T is unchanged (within noise). Small n: N pays for the extra beta pass and the scratch fill: 1.11-1.12x at n = 32; at n = 8 the table's 1.6x came from a per-call Float64Array allocation, which a module-level scratch removed (spot check after the change, 3 runs: 0.355 vs 0.296 us, about 1.2x).
The 128 'upper' rows with ~785 us (current upper N, current/proto upper T) are a bimodal outlier that shows up for both variants on the same code (the T path is the same code in both), probably cache-set aliasing at lda = 128; read 128 from the 'lower' rows.

Rerun one entry with `node bench/audit-0133/dsyrk/bench.mjs <current|proto|ref|exact> <n> [upper|lower] [N|T]`, which prints the median in microseconds. Rerun the whole table with `node bench/audit-0133/dsyrk/common/timing.mjs dsyrk 5`.

## Recommendation

**Convert.** Small, local change (one new function for N plus an epilogue tweak for T; ~150 lines, mostly the copied tile). Bit-identical on all branches including signed zeros, Inf/NaN, at no large-size cost. Effort: ~half a day including moving the Fortran fixture tests to exact comparison and dropping the backward-error tier text in DIFFERENCES.md. Keep bench/dsyrk-opt/check.mjs but at tolerance 0.

## Impact

Callers (8): dlauum, dpbtrf, dpotrf, dpftrf, dpstrf, dpotrf2, dpftri, dsfrk. dpotrf/dpotrf2/dpstrf call 'upper','transpose' (already value-identical) and 'lower','no-transpose' (departs); dlauum and dsfrk use both. Tests whose tolerances cite ticket 0133 or this kernel's order: lib/lapack/dpbtrf/test/test.strided.js (normwise comparator, "tickets 0133, 0145"), lib/lapack/dlauum/test/test.validate.js and lib/lapack/dpftri/test/test.validate.js and lib/lapack/dpotri/test/test.validate.js (invariance only across pure-addressing layouts "because dsyrk/dtrmm reorder"; note dsyrk itself, shipped and proto, is layout-invariant bit for bit in this harness, so the reordering they see comes from the other kernels), test/harness/LEARNINGS.md 2026-07-18 (dpftri/dsyrk). These could tighten only once dtrmm/dgemm/dtrsm are also exact.
