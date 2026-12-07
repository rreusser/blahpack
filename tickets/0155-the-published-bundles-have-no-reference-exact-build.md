---
id: 0155
title: The published bundles have no reference-exact build
status: open
area: base
opened: 2026-12-07
---

## Problem

Mixed real/complex arithmetic (a real times or divided into a complex value) goes through lib/mixed.js, which computes it componentwise; lib/mixed-exact.js computes it as gfortran does, the full complex operation with `( r, +0 )`, so results match the reference bit for bit (ticket 0152, docs/optimization-policy.md). Under Node the exact mode is `node --import ./bin/exact-mode.mjs` (`npm run test:exact`, a CI job), which resolves lib/mixed.js to lib/mixed-exact.js. The published bundles (dist/esm, dist/) are built from lib/ as it is, componentwise, and there is no exact variant: a user of the package who needs bit-for-bit agreement with LAPACK, in the sign of zero parts and in NaN where an operand is infinite, cannot get it.

A fix: build the bundles a second time with an esbuild plugin that resolves lib/mixed.js to lib/mixed-exact.js (the same substitution as bin/lib/exact-mode-hooks.mjs), publish them under a subpath or an export condition, and extend check:esm/check:dist and the size budget to cover them.

## Evidence

- The exact form's cost, componentwise against exact, Apple M-series, Node 24: zdrot N = 1000 1.7 to 1.8 us (+6.5%); zrot N = 1000 1.7 to 2.2 us (+27%); zlasr 200x200 67 to 79 us (+17%). V8 inlines every helper call (--trace-turbo-inlining): the cost is the added arithmetic, four multiplies by zero and eight adds per element on top of twelve operations. Writing the zero products once per element by hand gives the same time; regrouping ( A - z1 ) - ( B - z2 ) as ( A - B ) - ( z1 - z2 ) is not bit-identical (2667 of 228488 special-value cases differ); recomputing exactly only when an output is zero or not finite is slower (2.5 to 3.0 ns against 1.9 ns per element).
- With finite operands the two forms give the same bits for every nonzero result (lib/mixed.test.js), so the default loses no accuracy; a flipped zero can still reach a branch cut and give another valid result (zhgeqz: the conjugate Schur form).

## Reproduce

```bash
grep -c "mixed-exact" bin/build-esm.mjs bin/build-dist.mjs
```
