---
id: 0134
title: TypeScript consumers get no types: package.json exports name no declaration files, so every import is untyped
status: open
area: dist
opened: 2026-11-28
---

## Problem

Every module has `docs/types/index.d.ts`, but `package.json` gives TypeScript
no way to find it: each `exports` entry is a bare string pointing at the JS
(`"./lapack/zggev": "./lib/lapack/zggev/lib/index.js"`), there is no `types`
condition, no `typesVersions` and no top-level `types`. A TypeScript (or
type-aware editor) consumer of `@rreusser/blahpack/lapack/zggev` therefore
gets an untyped `any` import, so a wrong argument count, array type or option
string is not caught. This matters most for the ndarray-object form (ticket
0111), whose point is to accept stdlib ndarrays with their stdlib types
(`float64ndarray`, `complex128ndarray`, ...) checked at the call site.

## Evidence

- `node -e "console.log(require('./package.json').exports['./lapack/zggev'])"`
  prints `./lib/lapack/zggev/lib/index.js`: no `types` condition.
- `package.json` has neither `types` nor `typesVersions`.
- `bin/gen-exports.js` generates the map; it would need to emit
  `{ "types": "./lib/<pkg>/<routine>/docs/types/index.d.ts", "default": ... }`
  per subpath. The declaration files are already published (the `files`
  whitelist keeps `docs/types/index.d.ts`, dropping only `test.ts`); only
  the pointer to them is missing.

## Reproduce

```bash
node -e "const p=require('./package.json');console.log(p.types, p.typesVersions, p.exports['./lapack/zggev'])"
```
