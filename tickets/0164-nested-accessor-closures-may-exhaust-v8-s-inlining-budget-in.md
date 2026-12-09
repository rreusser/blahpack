---
id: 0164
title: Nested accessor closures may exhaust V8's inlining budget in hot routines
status: open
area: base
opened: 2026-12-09
---

## Problem

TurboFan inlines a callee of at most 27 bytes of bytecode unconditionally and spends a budget of 920 bytes per optimized function on everything else, hottest call site first; small callees count against it too. A routine that calls a nested helper or accessor closure at many sites can spend the whole budget, so its other calls (`maxnum`/`minnum`, BLAS-level helpers) stay real calls inside hot loops. Nothing measures this, so a routine can be several times slower than it needs to be with no visible cause.

## Evidence

- 2026-12-09 (ticket 0058): `dlasq5` read and wrote `Z` through 1-based accessor closures at 80 call sites. `--trace-turbo-inlining` showed `minnum` (54 bytes) considered at every sweep site and inlined at none; `dlasq1` took 55.5 ms at N = 1000 with `minnum` against 31.7 ms with `Math.min`. Indexing `z` directly in `dlasq2`–`dlasq6` brought `dlasq1` to 18.8 ms with `minnum` (39.1 ms on main before), bit-identical. Details in `docs/nan-minmax.md`, pattern 8 in `docs/performance-patterns.md`.
- 19 other `base.js` files define nested functions; the most are `zlansf` (10), `zhgeqz` (9), `dlansf` (9), `dlaqr2` (4), `dggbal`/`zggbal`/`dsapps` (3), `dlaqr5`, `dlaexc`, `zher`, `zher2` (2). Not yet checked whether any of them is called in a hot loop or starves inlining.

## Reproduce

```bash
grep -cE "^\t+function [A-Za-z]+\(" lib/*/*/lib/base.js | grep -v ":0" | sort -t: -k2 -rn
node --trace-turbo-inlining <script that calls the routine in a loop> 2>&1 | grep -E "Considering|Inlining .* into"
```
