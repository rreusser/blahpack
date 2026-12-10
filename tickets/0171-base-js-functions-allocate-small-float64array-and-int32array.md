---
id: 0171
title: base.js functions allocate small Float64Array and Int32Array scratch, and fixed-size complex workspaces, on every call
status: open
area: base
opened: 2026-12-10
---

## Problem

Ticket 0170 removed every per-call `Complex128` and small `Complex128Array` from `base.js` (CONVENTIONS X11, `lint:no-per-call-complex-alloc`). The real-valued counterpart remains: about 900 `new Float64Array( n )` / `new Int32Array( n )` with a literal `n <= 8` (one-element out-parameters such as `cs`, `sn`, `kase`, `isave`, `info`) are allocated on every call of 241 `base.js` functions, many of them inside loops of hot routines. Each is a heap allocation and a GC root a JIT cannot always scalar-replace. A few fixed-size complex workspaces are also allocated per call, outside X11's literal-size test: `zhseqr` allocates `Complex128Array( 2401 )` and `Complex128Array( 49 )` on its small-`N` path, and `ztgex2`, `ztgsy2`, `zlatdf`, `zpbtrf` and `zgbtrf` allocate fixed or small problem-sized complex arrays.

Profiles of the complex drivers put allocation and GC at 0.5% or less of the time, so the expected gain is smaller than 0170's. Measure it before converting.

## Evidence

- `dlahqr/lib/base.js:79-82` and eight more: 12 small typed arrays per call.
- `dgeev/lib/base.js:137-140`: six; `dlaqr5/lib/base.js:81,83,105`: three; `dtrevc3/lib/base.js:109-110`; `zlahqr/lib/base.js:159,241`.
- `zhseqr/lib/base.js:176-177`: `HL = new Complex128Array( 2401 )`, `WORKL = new Complex128Array( 49 )`.

## Reproduce

```bash
node -e 'const fs=require("fs"),{parse}=require("acorn"),w=require("acorn-walk");let n=0;for(const f of fs.globSync("lib/*/*/lib/base.js")){const s=fs.readFileSync(f,"utf8");w.fullAncestor(parse(s,{ecmaVersion:"latest",sourceType:"module"}),(x,a)=>{if(x.type==="NewExpression"&&/^(Float64|Int32)Array$/.test(x.callee.name)&&a.some(y=>/Function/.test(y.type))){const g=x.arguments[0];if(g&&(g.type==="Literal"&&g.value<=8||g.type==="ArrayExpression"))n++;}});}console.log(n)'
```

The same module-level approach applies (`bin/codemod-complex-scalars.mjs` case 5, extended to real typed arrays), with the re-entry check of `bin/check-complex-scalars.mjs` extended to cover them; a lint rule like `no-per-call-complex-alloc` then keeps them out.
