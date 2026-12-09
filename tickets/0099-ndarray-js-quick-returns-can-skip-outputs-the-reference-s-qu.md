---
id: 0099
title: ndarray.js quick returns can skip outputs the reference's quick return sets
status: resolved
area: wrappers
opened: 2026-11-25
resolved: 2026-12-09
---

## Problem

Some `ndarray.js` files repeat a quick return (`if ( N === 0 ) { return … }`) before calling `base.js`. CONVENTIONS V10 allows that. But the reference's quick return often sets an output first: `TAU = ZERO`, `RANK = 0`, `Z( 1, 1 ) = ONE`. The spec records these as `quickReturn[].sets`. A hand-written repeat that only returns leaves the output stale, while `base.js` (and the reference) would have set it.

How it was permitted:
- the wrapper replay (tickets 0065/0074) compares `<routine>.js` with `ndarray.js`, so a quick return both entry points share is invisible to it;
- nothing compares an `ndarray.js` quick return with the spec's `sets`;
- the existing zero-size tests start the output at 0, so a skipped `= 0` write passes them.

## Evidence

- **Fixed in the ticket 0094 PR, each with a regression test that fails on the old code:**
  - dlarfg, zlarfg and zlarfgp left `tau` stale at N = 0; zlarfgp's wrapper had the same early return;
  - dgelss left `rank` stale at M = 0 or N = 0.
- **Still unchecked:** the command below lists the `ndarray.js` files with an early `return` whose spec's quick return sets something other than `WORK( 1 )`, the workspace-query answer the JS API has no equivalent for. That is dlaswlq, dlatsqr, dpteqr, dsyev and zheev. Their `sets` may apply under a different condition than the JS early return (e.g. dsyev's `W( 1 ) = A( 1, 1 )` is the N = 1 case).

## Reproduce

```bash
node -e '
const fs=require("fs");for(const f of fs.readdirSync("spec")){if(!/^[a-z].*\.json$/.test(f)||f==="options.json"||f==="schema.json")continue;
const s=require("./spec/"+f);const qr=(s.quickReturn||[]).filter(q=>q.sets&&q.sets.length&&!q.sets.every(x=>/^WORK\( 1 \)/.test(x)));if(!qr.length)continue;
const p=["blas","lapack","arpack"].map(k=>"lib/"+k+"/base/"+s.routine+"/lib/ndarray.js").find(x=>fs.existsSync(x));if(!p)continue;
if(/\n\tif \([^\n]*\) \{\n\t\treturn [^\n]*;\n\t\}/.test(fs.readFileSync(p,"utf8")))console.log(s.routine,JSON.stringify(qr.map(q=>q.sets)))}'
```

## Evidence 2026-11-26

- dgeqp3 and zgeqp3 `base.js` return before initializing JPVT when min(M,N) = 0. The reference still runs its column-pivot setup there (`JPVT(J) = J` for free columns when M = 0 and N > 0). Found while fixing their workspace adaptation (ticket 0100); left unchanged.

## Evidence 2026-11-26 (D5d PR, ticket 0077)

- The wrapper replay's `zero-size` variant now also compares `ndarray.js` with `base.js` at each zero dimension, with every non-workspace float array filled with the same sentinel. It found that dporfs and dptrfs returned at N = 0 from `ndarray.js` without zeroing FERR and BERR, as the reference does. Both are fixed, with regression tests in `test.ndarray.js`.
- What's still open: 263 `ndarray.js` files return early at a zero dimension, and the variant samples only the first four recorded calls per module. A skipped output on another path can still hide.

## Resolution

Branch quick-returns-0099. New gate bin/quick-returns.mjs (CI step quick-returns, CONVENTIONS V10): every base.js early return that tests a size the reference's quick returns don't test needs a recorded review in test/quick-returns.reviewed.json (ok / undefined / helper). The audit of all 115 such returns (plus the listed dlaswlq, dlatsqr, dpteqr, dsyev, zheev wrappers) found 26 routines that skipped outputs the reference writes, each fixed with a gfortran reference case: dgesv, zgesv, dposv, zposv, dppsv, zppsv, dptsv, zptsv, dspsv, zspsv, zhpsv (nrhs = 0: factor A); dptsvx, zptsvx, dspsvx, zspsvx, dsysvx, zsysvx, zhesvx, zhpsvx (N = 0: RCOND, FERR, BERR); dgeqp3, zgeqp3 (M = 0: JPVT); dla_lin_berr, zla_lin_berr (N = 0: BERR); zlarzt (N = 0: T); zla_porfsx_extended, zla_herfsx_extended (no PREC_TYPE guard). The expert drivers dgesvx/zgesvx/zgbsvx/dposvx/zposvx/dppsvx/zppsvx were fixed earlier in PR #126 (ticket 0039). The 86 remaining candidates are reviewed: 60 ok (empty loops), 16 where the reference itself is undefined at that size (endless recursion in xgeqrt3/xgelqt3, division by zero in xgsvj0/xgsvj1, out-of-bounds reads in xlaein/xlarf1f/zlaqps, argument errors in zla_ge/herfsx_extended), 10 in helpers. Wrapper early returns are compared with base.js by the wrapper replay's zero-size variant, which zeroes each dimension in turn, so a wrapper return on a zero dimension is reached whichever calls it samples.
