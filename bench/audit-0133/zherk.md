# zherk — ticket 0133 audit

Scratch: bench/audit-0133/zherk/ (ref.mjs, proto.mjs, proto-nows.mjs, check.mjs, bench.mjs, nonfinite-demo.mjs). Shared harness/driver: bench/audit-0133/dsyrk/common/.

alpha and beta are real. gfortran evaluates REAL*COMPLEX as the full complex product with (r, +0) (signed zeros honoured, so GCC's tree-complex does not simplify it): value-identical to componentwise, differing only in the sign of a zero (CONVENTIONS C6). lib/mixed.js is componentwise; `node --import bin/exact-mode.mjs` swaps in mixed-exact.js. All "bit-identical" claims below are in exact mode; in default mode the same code differs only in signed zeros of real*complex results.

## Reference order

Complex product (a+bi)(c+di) = (a*c - b*d, a*d + b*c) (gfortran, no contraction at -ffp-contract=off -march=armv8-a).

- **N (A*A^H), upper/lower**: per column j: beta pass (beta = 0: C = 0; beta != 1: off-diagonal beta*C, diagonal beta*DBLE(C), imag 0; beta = 1: diagonal imag set 0). For l = 1..K in order, **if A(j,l) != 0**: TEMP = alpha*conj(A(j,l)); off-diagonal C(i,j) = C(i,j) + TEMP*A(i,l) (re: C.re + (tR*aR - tI*aI), im: C.im + (tR*aI + tI*aR)); diagonal C(j,j) = DBLE(C(j,j)) + DBLE(TEMP*A(j,l)) = C.re + (tR*aR - tI*aI), imag 0. Axpy form, alpha per term.
- **C (A^H*A), upper/lower**: off-diagonal TEMP = sum conj(A(l,i))*A(l,j) from 0, l in order; C = alpha*TEMP (beta = 0) or alpha*TEMP + beta*C. Diagonal RTEMP = sum DBLE(conj(a)*a) = sum (aR*aR - (-aI)*aI) from 0; C(j,j) = alpha*RTEMP (+ beta*DBLE(C(j,j))), imag 0. K = 0 with alpha != 0 still forms alpha*0.

## Where the shipped kernel departs

lib/blas/zherk/lib/base.js:

- **N, both uplo: departs.** Same dot form as the C branch (via csa/csb conjugation flags): accumulators from 0 (171-185, 230-244, offdiag 290-298), C = alpha*sum + beta*C at the end (187-196, 246-255, 300-308); diagonal alpha*sum(re^2+im^2) + beta*C (318-334). Departs in C-as-accumulator, alpha placement, and diagonal formula.
- **N: missing zero skip (a real bug, outside the finite-data scope).** zherk.f *does* skip A(j,l) = 0 in the N branch (`IF (A(J,L).NE.DCMPLX(ZERO))`, zherk.f loops 120 and 170). Ticket 0156 states "zherk has no such skip"; that is wrong. The shipped kernel has no fallback: A = [0; Inf], N = 2, K = 1, lower, alpha = beta = 1 gives C(1,0) = NaN+NaNi; the reference leaves C(1,0) unchanged (repro: node bench/audit-0133/zherk/nonfinite-demo.mjs). The prototype fixes this. Needs a ticket (0156 reopened or a new one).
- **C, both uplo: bit-identical** for finite data with K >= 1 (dot form from 0, same product association, alpha*TEMP + beta*C via mixed). Only K = 0 departs: early return at 112 gives beta*C instead of alpha*0 + beta*C (signed zero; 0 instead of NaN for non-finite alpha).

## Oracle

bench/zherk-opt/variants/v0-reference.js: value-identical on every branch (0 value mismatches over 66,744 calls); it uses componentwise real*complex rather than lib/mixed.js, so it differs from gfortran in signed zeros in 155 C-branch, beta = 0 calls even in exact mode. bench/audit-0133/zherk/ref.mjs (straight translation using lib/mixed.js): in exact mode bit-identical to gfortran on every branch, 0 mismatches including signed zeros.

## Prototype

bench/audit-0133/zherk/proto.mjs:

- N routes to new `axpyN()`: explicit beta pass (as the reference), diagonal first in reference order (C.re + (tR*aR - tI*aI)) with the ticket-0156 non-finite detection, then the same 2x2 complex register tile with accumulators loaded from C, c += TEMP_j*A(i,l), TEMP = alpha*conj(A(j,l)) precomputed per 2-column block into W (4K doubles) via mixed.rmulRe/rmulIm. Non-finite rows fall back to a new `reference()` loop with the zero skip.
- C: unchanged except that K = 0 runs the tile path (alpha*0 + beta*C).

Case matrix as dsyrk (13,392 cases / 66,744 calls, diag imag parts of C are random garbage): **exact mode: 0 mismatching bits, 0 signed-zero differences**; default mode: 0 value mismatches, 155 signed-zero-only calls (C branch, beta = 0, the C6 real*complex zero sign — same as v0). With Inf/NaN in A (exact mode): 0 mismatches.

Note: W is a module-level Float64Array that grows when needed, so a call does not allocate. Reentrancy is safe because the kernel is synchronous. Whether that pattern is acceptable in lib/ is a convention question; with a per-call allocation, small n is slower, as the timing notes say.

## Indicative timing

Interleaved processes, median of 5 rounds (the reference has 3 samples at 512), col-major, K = n, alpha = 0.7 (zher2k: 0.7-0.2i), beta = 0.3. Each sample is the median of 9 batches of at least 25 ms. Other audit agents were benchmarking at the same time. Times are in microseconds per call; "ref" is bench/zherk-opt/variants/v0-reference.js.

```
n     uplo  trans   current_us   proto_us    ref_us   proto/current  current/ref
8     upper N            0.48       0.78       0.59          1.638        0.806
8     lower N            0.47       0.77       0.59          1.632        0.802
8     upper T            0.48       0.48       0.63          0.989        0.763
8     lower T            0.47       0.47       0.61          0.998        0.771
32    upper N           17.57      19.22      27.49          1.093        0.639
32    lower N           17.67      19.08      27.52          1.080        0.642
32    upper T           17.55      17.55      32.55          1.000        0.539
32    lower T           17.69      17.53      31.84          0.991        0.556
128   upper N         1019.28     981.86    1676.48          0.963        0.608
128   lower N         1026.11     985.29    1671.13          0.960        0.614
128   upper T         1016.92    1017.76    2048.10          1.001        0.497
128   lower T         1025.48    1024.38    2030.07          0.999        0.505
512   upper N        65966.80   59618.10  109020.00          0.904        0.605
512   lower N        65070.60   59457.10  106792.00          0.914        0.609
512   upper T        63566.80   63569.60  127843.00          1.000        0.497
512   lower T        63286.20   63422.70  127925.00          1.002        0.495
```

Large-size cost: none. N is 0.90-0.91x at 512 and 0.96x at 128 (TEMP precomputed once per 2-column block. Without that the prototype was 1.20x at 512: bench/audit-0133/zherk/proto-nows.mjs). C is unchanged. Small n: about 1.09x at 32, and at 8 about 1.35x after the module-level scratch (0.64 vs 0.47 us; 1.63x in the table, which was before the change), from the separate beta pass and diagonal pass. Folding beta into the tile prologue would recover most of that.

Rerun one entry with `node bench/audit-0133/zherk/bench.mjs <current|proto|ref|exact> <n> [upper|lower] [N|T]`, which prints the median in microseconds. Rerun the whole table with `node bench/audit-0133/dsyrk/common/timing.mjs zherk 5`.

## Recommendation

**Convert.** Bit-identical in exact mode (value-identical by C6 in default mode, the same tier as every mixed real/complex translation), fixes the missing zero skip, and no large-size penalty once TEMP is precomputed per column block (the no-workspace variant was +20% at n = 512). Small-n overhead (~10% at n = 32) comes from the separate beta and diagonal passes; folding beta into the tile prologue would recover most of it if wanted. Effort: ~half a day plus tests (a skip fixture for the N branch).

## Impact

Callers (8): zhfrk, zpotrf2, zpstrf, zlauum, zpftri, zpbtrf, zpotrf, zpftrf. zpotrf uses 'upper','conjugate-transpose' (already bit-identical) and 'lower','no-transpose' (departs). Tests: lib/lapack/zpotrf/test/test.strided.js and lib/lapack/zpbtrf/test/test.strided.js (normwise comparators citing tickets 0133, 0145); lib/lapack/zlauum/test/test.validate.js, lib/lapack/zpotri/test/test.validate.js (layout-invariance restrictions blamed on blocked kernels; zherk is not the only one). test/harness/LEARNINGS.md 2026-07-18 notes zpftri is "immune" (consistent: zherk is layout-invariant).
