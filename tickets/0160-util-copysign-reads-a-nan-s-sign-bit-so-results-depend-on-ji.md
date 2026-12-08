---
id: 0160
title: util.copysign reads a NaN's sign bit, so results depend on JIT tier
status: resolved
area: base
opened: 2026-12-08
resolved: 2026-12-08
---

## Problem

`copysign( a, b )` in `lib/util.js` (ticket 0153, commit 95e1308082) returned `-|a|` when `b` was a NaN with its sign bit set, to match gfortran's `SIGN`, which is C `copysign`. A NaN's sign bit has no meaning to rely on: Fortran leaves `SIGN` of a NaN processor dependent, the hardware picks the sign of an arithmetic NaN (negative on x86, positive on ARM), and ECMAScript leaves NaN bit patterns to the engine. V8 changes them between its interpreter and optimized code, so every routine whose `SIGN` can see a NaN (through `dlanv2`, `dlarfg`, `dlartg` and the other 31 callers) returned different results for the same input depending on how warm the code was.

## Evidence

- `dhseqr` on its NaN-block test matrix (N = 5, `job = 'eigenvalues'`, INFO = 3), called 200 times in one process: WI came back `[0, NaN, NaN, √2, -√2]` on some calls and `[0, 0, 0, √2, -√2]` on others, in about one process in five.
- Wrapper replay (`node bin/wrapper-replay.mjs dhseqr`) failed intermittently on CI (PR #114: `transposed row-major: WI[1] NaN (expected 0)`), and locally with `REPLAY_MAX_CALLS=100000` in a different variant each time (`null-work column-major: WI[1] NaN (expected 0)`), because strided.js and the wrapper ran at different JIT tiers.
- With the NaN branch removed, 1,200 calls agreed every time.

## Reproduce

```bash
node --test --test-name-pattern=0160 lib/util.test.js lib/lapack/dhseqr/test/test.strided.js
```

## Resolution

`copysign` treats every NaN `b` as positive: `-|a|` only for `b < 0` or `b = -0`. That is deterministic on every engine and platform, and is what gfortran gives on ARM (where the fixtures are made) for a NaN produced by arithmetic. The ±NaN rows of the ticket 0153 test now expect `+|a|`; a new test calls `copysign` 100,000 times with NaNs made at run time (fails every run on the old code), and `dhseqr` has a repeat-call determinism test (fails about one run in four on the old code). All 1,094 tests of the 34 modules that call `copysign` pass, `dlanv2`'s `battery_447_temp-overflow` case included. LEARNINGS 2026-12-08.
