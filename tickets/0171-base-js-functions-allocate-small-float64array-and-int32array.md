---
id: 0171
title: base.js functions allocate small Float64Array and Int32Array scratch, and fixed-size complex workspaces, on every call
status: resolved
area: base
opened: 2026-12-10
resolved: 2026-12-10
---

## Problem

Ticket 0170 removed every per-call `Complex128` and small `Complex128Array` from `base.js` (CONVENTIONS X11, `lint:no-per-call-complex-alloc`). The real-valued counterpart remains: about 900 `new Float64Array( n )` / `new Int32Array( n )` with a literal `n <= 8` (one-element out-parameters such as `cs`, `sn`, `kase`, `isave`, `info`) are allocated on every call of 241 `base.js` functions, many of them inside loops of hot routines. Each is a heap allocation and a GC root a JIT cannot always scalar-replace. A few fixed-size complex workspaces are also allocated per call, outside X11's literal-size test: `zhseqr` allocates `Complex128Array( 2401 )` and `Complex128Array( 49 )` on its small-`N` path, and `ztgex2`, `ztgsy2`, `zlatdf`, `zpbtrf` and `zgbtrf` allocate fixed or small problem-sized complex arrays.

Profiles of the complex drivers put allocation and GC at 0.5% or less of the time, so the expected gain is smaller than 0170's. Measure it before converting.

## Evidence

- `dlahqr/lib/base.js:79-82` and eight more: 12 small typed arrays per call.
- `dgeev/lib/base.js:137-140`: six; `dlaqr5/lib/base.js:81,83,105`: three; `dtrevc3/lib/base.js:109-110`; `zlahqr/lib/base.js:159,241`.
- `zhseqr/lib/base.js:176-177`: `HL = new Complex128Array( 2401 )`, `WORKL = new Complex128Array( 49 )`.

## Resolution

Fixed on branch `real-scratch`. Measured first: moving the arrays of six routines (`dlaln2`, `dlaexc`, `dlahqr`, `dtrevc3`, `dtgevc`, `dhgeqz`) to module level made `dgeev` 10% faster at N = 12, so the rest followed. `bin/codemod-real-scratch.mjs` moved 854 small `Float64Array`/`Int32Array` allocations to module level (nested helper functions included, when they are only ever called), and `dstein`, `zstein` and `zsytrf` were converted by hand (234 modules in all). The local name is kept and bound to the module-level array, so only the allocation lines change. Each array is zeroed where it used to be allocated, except where a definite-assignment pass proves every element is written before it is read (592 of 871 sites), including through a callee that stores to the parameter on every path; each zeroing that remains and that no test noticed deleting is either killed by a new test (`Mout` in the eight `*evx` drivers that use `dstebz`, `X` in `dlaexc`) or recorded as an equivalent mutant with its proof. Results are bit-identical (full suite). Against `main`: `dgeev` 12% faster at N = 8 and 7% at N = 30 and 100, `dggev` 12% at N = 10 and 2% at N = 60, `dsyev` 3% at N = 10; large `dsyev`, `dgesvd` and `dgesv` unchanged.

CONVENTIONS X12 keeps them out: `lint:no-per-call-scratch-alloc` reports a per-call small real typed array in base.js, and `bin/check-complex-scalars.mjs` (CI) now also checks that no function using module-level real scratch is on a call cycle (unless every use of the array sits in a run of statements with no recursive call, as in `zgetrf2`), that no module taking a callback has any, and that no routine stores an array parameter where it outlives the call. The modules that take a callback (`dgees`, `dgges`, `zgees`, `zgges`) keep their per-call arrays, since user code could re-enter them; so do ARPACK's `state` arrays, which outlive the call.

Of the fixed-size complex workspaces, `ztgex2`'s and `ztgsy2`'s (called once per swap or block inside the reordering and Sylvester loops) are now module-level too. Left as they are, deliberately: `zhseqr`'s 49-by-49 embedding matrix, which only the rare fallback after `zlahqr` fails to converge for N < 49 allocates; `zpbtrf`'s and `zgbtrf`'s blocked work arrays, allocated once per factorization; and `zlatdf`'s problem-sized arrays.

## Reproduce

```bash
node -e 'const fs=require("fs"),{parse}=require("acorn"),w=require("acorn-walk");let n=0;for(const f of fs.globSync("lib/*/*/lib/base.js")){const s=fs.readFileSync(f,"utf8");w.fullAncestor(parse(s,{ecmaVersion:"latest",sourceType:"module"}),(x,a)=>{if(x.type==="NewExpression"&&/^(Float64|Int32)Array$/.test(x.callee.name)&&a.some(y=>/Function/.test(y.type))){const g=x.arguments[0];if(g&&(g.type==="Literal"&&g.value<=8||g.type==="ArrayExpression"))n++;}});}console.log(n)'
```

The same module-level approach applies (`bin/codemod-complex-scalars.mjs` case 5, extended to real typed arrays), with the re-entry check of `bin/check-complex-scalars.mjs` extended to cover them; a lint rule like `no-per-call-complex-alloc` then keeps them out.
