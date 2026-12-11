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

lib/util.js has a correctly rounded `log`, and every module calls it instead of `Math.log` (dlanv2, dlarnv, zlarnv, dlarrb, dlarrd, dlarre, dlarrj, dlarrk, dlarrv, zlarrv, dlartgp, dlasdt, dstebz, iparmq, zlargv). Lint rule `no-math-log` keeps `Math.log` and stdlib `ln` out of module code.

Matching libm bit for bit is not possible with a published algorithm: macOS libm's `log` is not correctly rounded. Over two million arguments across the whole range it differs from the correctly rounded value 317 times, each a near tie (the exact value within 0.007 ulp of a midpoint; checked with 50-digit Python `decimal` logarithms). So `util.log` is correctly rounded instead (x = 2^k m, m within 1/256 of a table point c = 1 + j/128, k ln 2 + log c + 2 atanh((m-c)/(m+c)) summed in double-double, the table built at load from a double-double series). It agrees with gfortran's `LOG` except at those ties, where it is the more accurate: every integer up to 9,169, all but 14 up to 200,000, and all but 2 of the 28,525 cases in test/fixtures/libm_log.jsonl (test/fortran/test_libm_log.f90; lib/util.test.js lists the two). It costs about 19 ns a call against 5 ns for `Math.log`.

dlarre's tests no longer loosen WERR/WGAP for blocks of order 3: every case is compared bit for bit. iparmq's single-precision `LOG( REAL( NH ) )` is still emulated by rounding the double result to single (`Math.fround`), which matches gfortran's single-precision LOG on every integer up to 73,908; the first difference, at 73,909, is a double-rounding case (the double result rounds to a different single than the correctly rounded single would be). iparmq only takes nint( log( NH )/log( 2 ) ) of it, which a last-bit difference changes only at a tie.
