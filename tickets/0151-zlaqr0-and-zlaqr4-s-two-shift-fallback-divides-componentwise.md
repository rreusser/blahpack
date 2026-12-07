---
id: 0151
title: zlaqr0 and zlaqr4's two-shift fallback divides componentwise and no test reaches it
status: open
area: base
opened: 2026-12-07
---

## Problem

zlaqr0 and zlaqr4 (`IF( KS.GE.KBOT )`, zlaqr0.f around line 590) compute two shifts from the trailing 2x2 block when the shift computation fails: `AA = H( KBOT-1, KBOT-1 ) / S`, `CC`, `BB`, `DD` likewise, and `TR2 = ( AA+DD ) / TWO`. Each is COMPLEX*16 divided by a real, which gfortran computes as Smith's division by (S, +0) (ticket 0143). The JS divides componentwise, so the shifts can differ from the reference's in the sign of a zero.

The ticket 0143 sweep changed these sites to `cmplx.divTo` and then reverted them. No test reaches the branch, so the value-mutant gate (CONVENTIONS T5) could not pass on the changed lines. The branch runs only when ZLAHQR (or ZLAQR4) fails to converge on the NS x NS shift block, after aggressive early deflation returned fewer than NS/2 shifts. 200,000 random small matrices with entries in {0, ±1, ±i, 2, 0.5, 1+i}, plus cyclic permutations, never made ZLAHQR fail. A NaN or Inf in the block reaches the branch, but the following sweep then fills H with NaN, and every variant of the branch gives the same output.

To close it: find a finite input on which ZLAHQR fails to converge within its iteration limit (or prove none exists, and record the branch as unreachable), then make the change with a test against the reference.

## Evidence

- `lib/lapack/zlaqr0/lib/base.js` and `lib/lapack/zlaqr4/lib/base.js`, the `if ( ks >= kbot )` branch: `const aaR = Hv[ ... ] / sR;` and the rest.
- Value-mutant run of the 0143 sweep (2026-12-07): 7 survivors in each module on these lines (deleted divisions and `kbot - 1` -> `kbot`), none killable by a known input.
- 2026-12-07 (ticket 0149 work): the same branch holds `RTDISC = SQRT( -DET )`, written as a local textbook square root that ignores the sign of a zero imaginary part. It stays, with the divisions, until the branch is reachable; rule `blahpack/no-local-complex-sqrt` exempts these two files citing this ticket. A further 6.8 million small structured matrices (n = 2..8: entries from {0, ±1, ±i, 2, 0.5, 1+i, ±0.75, 3}, unitary Hessenberg matrices with a corner phase in 24 steps, negacyclic matrices, whose real shifts are equidistant from each conjugate eigenvalue pair) never made ZLAHQR fail: the exceptional shifts move the iterate off the symmetric case, and the complex Wilkinson shifts of the resulting 2x2 blocks then converge.
- 2026-12-07 (ticket 0152 sweep): routing this branch's mixed sites through lib/mixed.js (CONVENTIONS C6: `AA`..`DD = H/S`, `TR2 = ( AA+DD )/TWO`, `( TR2 ± RTDISC )*S`) left the same value-mutant survivors, so those hunks were reverted again; the branch is the one place in zlaqr0 and zlaqr4 not routed through lib/mixed.js. The two `W(I) = H(I,I) + WILK1*CABS1(..)` sites outside it are routed (`hiiI + 0.0`).

## Reproduce

```bash
grep -n "if ( ks >= kbot )" -A12 lib/lapack/zlaqr0/lib/base.js lib/lapack/zlaqr4/lib/base.js
```
