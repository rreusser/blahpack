---
id: 0172
title: Math.log differs from libm log in the last bit for some arguments, e.g. log(3)
status: resolved
area: base
opened: 2026-12-10
resolved: 2026-12-11
---

## Problem

gfortran's `LOG` calls libm `log`, which on the machine that generates the fixtures (macOS arm64) is correctly rounded for every argument tried. V8's `Math.log` (fdlibm-derived) is not: it is 1 ulp below for some arguments. Every `base.js` that takes a logarithm can therefore miss the reference by an ulp, and the difference propagates into tolerances and iteration counts derived from it. In dlarre, `RTOL = LOG( DBLE( IN ) ) * FOUR * EPS` gives a different RTOL for blocks of order 3, 14, 48, 74, ..., so WERR/WGAP of those blocks differ by about 1 ulp, and its tests have to allow that on those fields.

This is the logarithm counterpart of ticket 0150 (hypot). The fix is a `log` in `lib/util.js` that matches libm's (correctly rounded, e.g. a table-based log with a double-double correction), checked against gfortran's `LOG` on a large sample, then used by every base.js call site.

## Evidence

- 36 of the integers 1..2000 differ: 3, 14, 48, 74, 185, 299, 308, 334, 343, 346, 362, 657, ... (gfortran -O2 -ffp-contract=off `LOG( DBLE( I ) )` vs `Math.log( i )`, compared bit for bit).
- `Math.log` in base.js: dlanv2, dlarnv, dlarrk, dlarrv, dlartgp, dlasdt, iparmq, zlarnv, zlargv; dlarre's RTOL (ticket 0105 PR, found while translating it; its test allows ~1 ulp on WERR/WGAP for 7 cases because of this).

## Reproduce

```bash
node -e 'const b=new DataView(new ArrayBuffer(8));b.setFloat64(0,Math.log(3));console.log(b.getBigUint64(0).toString(16))'  # 3ff193ea7aad030a; gfortran LOG(3d0): 3ff193ea7aad030b
```

## Resolution

Won't match; documented instead. PR #148 replaced `Math.log` with a nearly correctly rounded `util.log` (no misrounding found in 307,393 arguments checked against 50-digit decimal logarithms; macOS libm itself misrounds 317 near ties in 2,000,000). It was reverted: reproducing libm buys bit-identical results and nothing else, neither libm nor V8 is meaningfully more accurate, and the same reasoning would have to extend to `sin`, `cos`, `atan2` and `log10`, which differ from gfortran for 4.3%, 4.8%, 18% and 2% of arguments (`pow`: none; 200,000 arguments each).

docs/fortran-evaluation-order.md, "Elementary functions differ in the last bit", now states the policy: module code calls JavaScript's `Math` functions, values derived from them may differ from the reference in the last bits, and a test that compares such a field allows a few ulps with a reference to that section. dlarre's LOG3 tolerance cites it.
