---
id: 0170
title: Complex routines allocate a Complex128 or small Complex128Array on every call, in hot loops too
status: resolved
area: base
opened: 2026-12-10
resolved: 2026-12-10
---

## Problem

`base.js` functions built complex scalar arguments with `new Complex128( re, im )`, took `zdotc`/`zdotu` results as fresh `Complex128` objects, and allocated one- to four-element `Complex128Array` scratch, on every call and often inside loops. Profiles put the stdlib object code at 20% of `ztrevc3`'s time (half of it `zdotc`'s return value, half `zlatrs`'s scalars) and 5-6% of `zgeev`'s and `zgees`'s (`ztrexc`'s scratch, `zlarf1f`'s scalars). Nothing kept new code from adding more.

## Evidence

- 263 sites in 96 `base.js` files on `origin/main` at 1309d7c41c: 201 `new Complex128`, 62 small `new Complex128Array` (`lint:no-per-call-complex-alloc` run over that tree).
- Fixed: `zdotcAssign`/`zdotuAssign` write the parts to an output array (28 internal callers use them); scalar arguments are module-level `{ re, im }` objects set just before the call; scratch arrays are module level, zeroed where they used to be allocated. Every result is bit-identical (full suite and exact mode pass; benchmark output hashes match).
- Min of 9 alternating runs against `origin/main`: `ztrevc3` (N = 200) 0.75x the time, `zgees` (100) 0.86-0.93x over two runs, `zgeev` (100) 0.95x, `zgesvd`, `zheev`, `zhegv`, `zhetrd`, `zgetrf`, `zgeqrf`, `zgebrd`, `zgehrd` 0.98-0.99x.
- Guarded by CONVENTIONS X11: `lint:no-per-call-complex-alloc`, and `bin/check-complex-scalars.mjs` (CI) for what makes the reuse safe: no import cycle, no recursive call while an object holds a value, every `Complex128` parameter only read.
- The real-valued counterpart (about 900 small `Float64Array`/`Int32Array` per call) is ticket 0171.

## Resolution

Fixed on branch `complex-scalars`. `zdotcAssign`/`zdotuAssign` give internal callers a dot product without an object; `bin/codemod-zdot-assign.mjs`, `bin/codemod-complex-scalars.mjs` and `bin/codemod-complex-tidy.mjs` rewrote 263 sites in 96 modules to module-level `{ re, im }` arguments, module constants and module-level scratch, bit-identical. CONVENTIONS X11 keeps them out: `lint:no-per-call-complex-alloc` reports a per-call `new Complex128` (other than a returned result or a caller's callback) or small `Complex128Array` in base.js, and `bin/check-complex-scalars.mjs` (CI) checks what makes the reuse safe. The value-mutant gate exposed untested lines on the touched calls in 27 modules; reference-fixture tests now cover them, and four mutants are recorded as proven equivalent (zhpgst, zlaqr0, zlaqr4). The real-valued counterpart is ticket 0171.

## Reproduce

```bash
node bin/check-complex-scalars.mjs
bin/lint.sh lib/lapack/ztrevc3/lib/base.js
```
