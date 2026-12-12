---
id: 0133
title: Five BLAS kernels keep a reordered summation by design (X8), so LAPACK through them is bit-exact only in exact mode
status: open
area: accuracy
opened: 2026-11-28
---

## Problem

Several JS BLAS kernels are optimized in a way that reorders floating-point summation. Their `DIFFERENCES.md` puts them in the "backward error" verification tier of `docs/optimization-policy.md`. Each kernel is gated against its own preserved reference variant at a tolerance, which is fine for that kernel. But every LAPACK routine above a reordered kernel inherits the reordering, so its outputs can no longer be compared bit for bit with the reference Fortran fixtures, which CONVENTIONS T1 asks for ("a difference is a bug, not a tolerance").

The reorders themselves are considered divergences under CONVENTIONS X8 (2026-12-08): measured, documented in each module's README and `DIFFERENCES.md`, and gated against preserved reference variants. What stays open is their cost to testing. Fixture tests above these kernels need tolerances, and a tolerance cannot tell a rounding-order difference from a real translation bug. On an ill-conditioned input, a one-ulp difference in a kernel grows far beyond rounding (ticket 0120: about 1e-9 relative in dgehrd, and a flipped eigenvector sign and RCONDV = 0.20 against 0.58 in dgeevx). Each such case then costs an investigation, or gets left out of a test battery.

## Evidence

- **Reordered kernels** (their `DIFFERENCES.md` says "Verification tier: backward error"): dgemv, dnrm2, dznrm2, dsymm, dsymv, dsyr2k, dsyrk, dtrmm, dtrmv, dtrsm, dtrsv, zgemm, zgemv, zhemm, zhemv, zher2k, zherk, ztrmm and ztrsm. dgemm's `DIFFERENCES.md` compares it with stdlib and does not state a tier.
- **Ticket 0120 (dgehrd on the graded 8×8 input):**
  - The first operation that differs from the reference is dnrm2 of A(3:8,1) inside step 1's DLARFG. dnrm2's four-accumulator fast path gives 3480.3759853148176, and the reference's left-to-right Blue loop gives 3480.375985314817, one ulp apart.
  - When dnrm2 is swapped for `bench/dnrm2-opt/variants/v0-reference.js`, all 7 steps of the reduction (every tau, every beta and every entry of A after each step) and the final DGEHRD output match gfortran -O2 bit for bit.
  - The input is ill-conditioned for the reduction. A one-ulp change to A(8,1) alone moves H(8,7) by 2.2e-9 relative in the JS, while the backward error ‖QHQᵀ − A‖/‖A‖ is 2.5e-16 with the fast path and 1.9e-16 with the reference order.
- **Ticket 0110's notes** list "rounding-level differences" as the largest class of surviving value mutants, and "a test-only reference-order summation mode for ddot and dnrm2" as tooling that would make the rest cheap.
- **ddot and dasum were not optimizations but translation slips.** Their unrolled blocks computed `dtemp += ( a + b + ... )`, where the reference evaluates `DTEMP + a + b + ...` from left to right. Both are fixed in the ticket-0120 PR, with Fortran regression cases (`reference_order` in `test/fixtures/ddot.jsonl` and `test/fixtures/dasum.jsonl`).

### 2026-12-04 (ticket 0121): dlaqr4 eigenvalue order

- With every fixture rebuilt without fused arithmetic, `dlaqr4: 80x80 multishift` failed: the same spectrum (to 6.5e-15 relative) in a different order. Bisected with hex dumps of H after each DLAQR2 and DLAQR5 call, then of T and V inside the fourth DLAQR2 call (KBOT = 74): the first difference is dnrm2 of six entries in the first DLARFG of DLAQR2's DGEHRD (JS 0x3FC63C9F42F3AD47, reference 0x3FC63C9F42F3AD48). The one-ulp change flips a near-tied deflation and the eigenvalues come out in another order. With `bench/dnrm2-opt/variants/v0-reference.js` swapped in, all 19 tests of the old `test.strided.js` pass, unsorted. The test now compares that case's spectrum and cites this ticket; switching dnrm2 to the reference order would let it compare the order again.

### 2026-12-05 (ticket 0144): zla_porfsx_extended and zla_gerfsx_extended

- Their fixture tests compare with `max(|expected|, 1)` as the denominator, so the backward errors and error bounds (all near 1e-17) are only checked to 1e-12 or 1e-13 absolute: any value that size passes. Made truly relative, zla_gbrfsx_extended and dla_gbrfsx_extended match their fixtures bit for bit (they call zgbmv and dgbmv, which are not reordered). zla_porfsx_extended (zhemv) and zla_gerfsx_extended (zgemv) do not: Y is one ulp off (porfsx `y[1]` −0.18749999999999994 against −0.1875; gerfsx `Y[0]` in three cases), and the backward error then differs by 20% (6.17e-18 against 5.05e-18; 3.34e-17 against 3.84e-17). This was so before ticket 0144's change as well. That fits the reordered zhemv and zgemv, but was not bisected. Their comparators were left as they were (ticket 0145).

### 2026-12-09 (ticket 0061): zgeevx RCONDE

- zgeevx's `sense = 'both'` test had been weakened to "finite and positive", with a comment blaming a rotated Schur form. Bisected with hex dumps: T, VL and VR match the reference bit for bit at the ZTRSNA call; RCONDE(3) is one ulp off because ZTRSNA's DZNRM2 of the unnormalized right eigenvector gives 0x3FEF3CD0AEC2D7D2 against the reference's ...D7D1. The test now compares every output with a bit-level fixture (`n3_sense_b_bits`): bit for bit in the exact mode, within 4 eps otherwise.

### 2026-12-12 (ticket 0048): dlaqr0 80x80

- `hess_80x80` and `hess_80x80_eigonly` give dlaqr4's 80x80 symptom: the same spectrum (6.2e-15 relative, sorted) with indices 28-31 and 64-67 in another order. In the reference-exact mode WR and WI match unsorted, bit for bit; the tests follow dlaqr4's pattern.

### 2026-12-12 (ticket 0048): dgerqf 40x40 and 40x35

- The fixture's blocked-path inputs are rank-deficient (many R diagonals near 1e-16), so dnrm2's order picks the null-space reflectors: in the default mode A and TAU differ by O(1) (A max 1.49 at scale 3.58), while R·Rᵀ agrees to 1.2e-15. In the reference-exact mode A and TAU match bit for bit; the tests assert that, and R·Rᵀ otherwise.

### 2026-12-10 (ticket 0169): dlaqr2 windows with small graded subdiagonals

- 3 of 6000 generated dlaqr2 inputs differed from the reference by up to 1e-7 in H and Z. Bisected: the first difference is dnrm2 in the spike reflector's DLARFG (one ulp), grown by DGEHRD of the ill-conditioned window. With the reference-order dnrm2 (exact mode) all three match bit for bit. They are now fixtures (`lib/lapack/dlaqr2/test/fixtures/battery_dnrm2.json`), compared bit for bit in the exact mode and within 5e-7 otherwise.

### 2026-12-08: audit of all 20 kernels (`bench/audit-0133/`)

- Every reordered kernel (the 19 above plus dgemm) can get the reference's per-element order back while keeping its tiling. Each has a prototype that matches gfortran bit for bit on every branch, over sizes 0..33, 64 and 129 and several layouts. Reports, prototypes, Fortran drivers and benches are in `bench/audit-0133/`; its README has the table.
- Large-size cost on a quiet machine (`bench/audit-0133/retime.out`):
  - none or within 2%: dtrmv, dtrsv, dgemv, zgemv, dsymv, zhemv, dsymm, zhemm, ztrmm, dgemm NN; faster: zgemm NN/NC, dsyrk, zherk, zher2k;
  - 3-10%, worth tuning before conversion: dtrmm 3%, ztrsm 4-5%, dgemm TT 5% (the dropped K-panels), dtrsm (R,U,T) 7%, dsyr2k 10% at n = 128 (parity at 512);
  - set by the reference order itself: dtrsm (L,T,L) and (R,N,L) 1.45-1.56x (a row starts only once the row below is solved), dnrm2 2.2x and dznrm2 1.6x (one chain of rounded adds).
- Real bugs found: dznrm2's combine (ticket 0157), zgemm's missing K = 0 quick return (ticket 0158), zherk's missing zero skip (ticket 0156, reopened).
- Oracles that are not the reference: `v0-reference.js` of dsymv (upper), zhemv (upper), zgemm, zhemm (side R), dsyr2k (no-transpose), zher2k and dznrm2. Fixed 2026-12-08: all seven now match gfortran bit for bit on every branch.
- 2026-12-08 decision: convert none of the 20 kernels. Each keeps its order for speed and documents it in its README ("Known divergence from the reference implementation", generated from `lib/index.js`, citing this ticket) and DIFFERENCES.md. Exactness is preferred where it is cheap, but not forced where the order is a deliberate choice (tiling, multiple accumulators). The bugs and oracles above are fixed (tickets 0156, 0157, 0158), and five more K = 0 shortcuts too. The reference-order prototypes in `bench/audit-0133/` stay as the starting point for any later conversion. This ticket stays open while the LAPACK tests above these kernels need tolerances. A fix in the spirit of C6: an exact test mode that swaps in the reference-order kernels (the audit's prototypes), so the LAPACK suite compares bit for bit while the shipped kernels keep their order.
- Tests: 162 LAPACK test directories cite this ticket. Nearly all reach several reordered kernels, so a tolerance drops only when all of them are exact. With trsm/trmm alone, 4 can drop theirs (zhetrs2, zpotrs, zsytrs2, ztrtri); 14 more with gemm as well; with gemv alone, 6 more plus zla_gerfsx_extended.

### 2026-12-08: conversion (branch `exact-kernels`, CONVENTIONS X8)

- The 2026-12-08 decision above is reversed under X8 (match by default; diverge only where matching costs more than a little). Each kernel was converted from its audit prototype onto the current `base.js`, checked against gfortran (`-O2 -ffp-contract=off -march=armv8-a`) on every branch and layout, pinned with `refOrder_*` Fortran fixtures that fail on the old code, timed old against new, and its bench gate made bit for bit against `v0-reference.js`. Module-level fixed buffers processed in strips replace problem-sized scratch (no per-call allocation, D4).
- **Bit for bit on every branch:** dtrmv, dtrsv, dgemv, zgemv, zgemm, dsyrk, zherk, zher2k, zhemv, dsymv, dgemm, dsymm, zhemm, dtrmm, ztrmm.
- **Kept divergent, rounding of nonzero results only** (zero results, signs included, and Inf/NaN match the reference on every branch):
  - dnrm2, dznrm2: the reference order is 2.2x and 1.6x slower (one chain of rounded adds).
  - dtrsm (left, lower, transpose) and (right, lower, no-transpose): 1.44-1.56x (a row starts only once the row below is solved).
  - ztrsm (left, lower, transpose / conjugate-transpose) and (right, lower, no-transpose): the best exact kernel (1x4) costs 3.4-7.6% at n = 512-1024.
  - dsyr2k `trans = 'no-transpose'`: a fused reference-order tile costs 8-11% at n = 256 and 11-19% at n = 1024 (V8 spills registers in it); kept at `bench/audit-0133/dsyr2k/conv/exact-base.js`.
- **Signed zeros are behavior (X8(c)).** The tiled kernels multiplied through the reference's `IF (X.NE.ZERO)` skips, and on a reordered branch the summing order alone also decides a zero's sign (`-0 - (-0)` is +0, `-0 - (+0 + -0)` is -0). Every converted or kept kernel now recomputes exactly-zero results in the reference's order (dtrmm, ztrmm, dsyrk, zherk, ztrsm, dtrsm, dsyr2k).
- **Exact test mode:** `bin/exact-mode.mjs` now also gives the callers of each kept-divergent kernel its `v0-reference.js` (`bin/lib/exact-mode-hooks.mjs`, list `DIVERGENT`), so in `npm run test:exact` every LAPACK routine sees reference-exact BLAS end to end. The kernel's own tests keep the shipped code.
- **Found on the way:** dgemv/zgemv wrappers took the offset of `x`/`y` from the wrong length with a transpose and a negative stride (fixed, LEARNINGS); NaN-poisoned padding hid dropped offsets behind the non-finite scans' fallback to the reference path (LEARNINGS).
- **Still open here:** the 162 LAPACK test directories that cite this ticket keep their tolerances until each is tightened: exact in both modes where nothing divergent is on its path, otherwise exact in the reference-exact mode. dlatrs, zsytrs and dgelss are done. The rest follows in its own PR; this ticket closes with it.

## 2026-12-08: LAPACK test sweep (branch `tighten-0133`)

The 97 LAPACK test dirs that cited this ticket were re-examined. Each fixture
comparison is now exact against the Fortran reference in both modes, unless
its call path reaches a kernel that still diverges by design (`dnrm2`,
`dznrm2`, `dsyr2k` no-transpose, the outward `dtrsm`/`ztrsm` branches); those
compare bit for bit in the reference-exact mode and keep a normwise tolerance
in the default mode, citing this ticket and naming the kernel. 40 test dirs
still cite it, all for that reason.

Making the comparisons exact exposed faithfulness defects the tolerances had
hidden, fixed in the same PR: regrouped `Y = Y + A + B` sums in 27 routines
(ticket 0161), stdlib `cabs` in place of gfortran's `ABS` in 4 (lint rule
`no-naive-complex-modulus` now rejects it), `dgeqrt`/`zgeqrt` calling the
unblocked panel kernel where LAPACK uses the recursive one, and several test
inputs that did not reproduce the Fortran test's (WORK too small for the
blocked path in `dormrq`/`dormql`, a wrong `ULP` in `dlaein`, `zpprfs`
refining from the fixture's answer). Inputs built with `Math.sin`/`Math.cos`
keep a tolerance (ticket 0162).

This ticket stays open as the record of the by-design divergence: it closes
when no kernel is left in `DIVERGENT` (`bin/lib/exact-mode-hooks.mjs`).

- 2026-12-08 (ticket 0161 audit): some non-reference bench variants split complex products inside a longer sum (`yr + ar*xr - ai*xi` instead of `yr + ( ar*xr - ai*xi )`): `bench/zher2k-opt`, `ztrmm-opt`, `zgemm-opt` and `zhemm-opt` v1 and later, `bench/zhemv-opt` v1, and the real sums in `bench/dsymv-opt` v1. Not shipped and not compared bit for bit; a variant promoted into `lib/` must regroup them (or carry them as an X8 divergence).

## Reproduce

```bash
node --input-type=module -e "
import dnrm2 from './lib/blas/dnrm2/lib/base.js';
import ref from './bench/dnrm2-opt/variants/v0-reference.js';
import dgehrd from './lib/lapack/dgehrd/lib/base.js';
const n = 8, A = new Float64Array( n*n ); let s = 1;
for ( let j = 0; j < n; j++ ) for ( let i = 0; i < n; i++ ) { s = ( s*16807 ) % 2147483647; A[ i+j*n ] = ( s/2147483647 - 0.5 ) * 4**( i-j ); }
console.log( 'dnrm2 of A(3:8,1): fast path', dnrm2( 6, A, 1, 2 ), 'reference order', ref( 6, A, 1, 2 ) );
const H = ( B ) => { B = B.slice(); dgehrd( n, 1, n, B, 1, n, 0, new Float64Array( n ), 1, 0, new Float64Array( 64 ), 1, 0 ); return B; };
const B = A.slice(); B[ 7 ] *= 1 + 2**-52;
console.log( 'H(8,7):', H( A )[ 55 ], 'after a 1-ulp change to A(8,1):', H( B )[ 55 ], 'reference DGEHRD: -0.7514763617159963' );
"
```
