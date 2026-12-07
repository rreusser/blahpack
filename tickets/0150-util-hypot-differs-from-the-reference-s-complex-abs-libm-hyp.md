---
id: 0150
title: util.hypot differs from the reference's complex ABS (libm hypot) in the last bit for about 5% of ordinary inputs
status: resolved
area: base
opened: 2026-12-07
resolved: 2026-12-07
---

## Problem

gfortran's runtime `ABS` of a COMPLEX*16 value (and LAPACK's DLAPY2 sites that the port maps to it) calls libm `hypot`/`cabs`. On this machine (macOS arm64, where the fixtures are generated) that `hypot` is more accurate than `sqrt( x*x + y*y )`. `hypot` in `lib/util.js` is `sqrt( x*x + y*y )` with power-of-two rescaling for underflow and overflow. Ticket 0146 moved every complex-ABS site to it on the evidence of one value that happens to agree. On ordinary inputs it differs from the reference in the last bit about 5.6% of the time.

Every routine that takes a complex modulus therefore misses the reference by an ulp now and then: the complex norms, the unit-modulus scalings `SC = DCONJG( SC ) / ABS( SC )` in zlahqr, zgebal and others, and the pivot tests. Where the modulus scales a vector, the phase of a Schur vector or eigenvector changes. Bit-for-bit comparison with the reference is then impossible: zlahqr's 4x4 and partial-active-block fixtures cannot be compared bit for bit for this reason.

The fix is a `hypot` in `lib/util.js` that matches libm's, for example a correction step after the square root (Borges, "An Improved Algorithm for hypot(a,b)", 2019, the fused-multiply-add-free variant with a Dekker two-product). It must be checked against gfortran's `ABS` on a large random sample plus edge cases, cost little more than the current one, and stay the one place the modulus is computed.

## Evidence

- `hypot( 2/3, 1/3 )`: `util.hypot` gives `0x3FE7D9F4CF754635`; gfortran `ABS( (2/3, 1/3) )` at `-O2 -ffp-contract=off` gives `0x3FE7D9F4CF754634`, and so do libm `hypot` and `cabs`.
- Over 20,000 LCG pairs in [-2, 2]^2: `util.hypot` differs from gfortran's `ABS` in 1,129 cases (5.6%), `Math.hypot` in 7,604, the naive `sqrt( x*x + y*y )` in 1,129 (the same cases: in range, util.hypot is the naive form).
- Found during the ticket 0143 sweep (zlahqr's mutant tests, 2026-12-07).

## Reproduce

```bash
# scratch programs saved with the ticket 0143 work; any Fortran program printing ABS( DCMPLX( A, B ) ) in Z16.16 will do
printf "1\n0.66666666666666663 0.33333333333333331\n" | ./habs   # 3FE7D9F4CF754634
node -e "import('./lib/util.js').then(m=>{const b=new DataView(new ArrayBuffer(8));b.setFloat64(0,m.hypot(2/3,1/3));console.log(b.getBigUint64(0).toString(16))})"   # 3fe7d9f4cf754635
```

## Resolution

Fixed in 963bb8ea57. util.hypot now computes macOS libm's cabs, sqrt(fma(b, b, a*a)) with a = max and b = min of the magnitudes, emulating the fma with util.fmaSquare (Dekker product, TwoSum and a rounding-tie fix), with 2^±600 scaling outside [2^-450, 2^500]. It matches gfortran's ABS bit for bit on 3681 cases, including 600 constructed ties; fmaSquare is checked against an exact BigInt fma. Routines whose reference calls DLAPY2 (zhetf2, zhetf2_rk, zhetf2_rook) now call the dlapy2 module instead. LEARNINGS 2026-12-07.
