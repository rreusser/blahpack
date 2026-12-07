---
id: 0037
title: The README, `repl.txt` and `index.d.ts` of about 640 modules show the wrong call signature
status: open
area: docs
opened: 2026-11-20
---

## Problem

The strided-wrapper codemods (PR #19) and the spec renames (PRs #25–#27) changed `lib/<routine>.js` signatures, but the generated docs were not regenerated, and nothing compares them with the code. A user following the README or the TypeScript types passes arguments the wrapper does not take. PR #19 ("Known gaps, not gated") and PR #26 ("`docs/types/index.d.ts` are not updated") recorded this in prose only.

## Evidence

Comparing each module's `function <r>( ... )` in `lib/<r>.js` with its docs, over 912 modules:
- `docs/repl.txt` `{{alias}}( ... )`: 652 differ.
- `README.md` `#### <r>( ... )`: 637 differ.
- `docs/types/index.d.ts` first call signature: 634 differ.
- Example: `ddot( N, x, strideX, y, strideY )` is documented in all three as `( N, x, strideX, offsetX, y, strideY, offsetY )`, and the `.d.ts` says it returns `Float64Array`.
- `docs/types/test.ts` (the scaffold's type tests) assert the same wrong signatures, e.g. `ddot( 10 ); // $ExpectType Float64Array`, and nothing compiles them: `tsconfig.json` includes only `lib/*/base/*/lib/*.js`.
- `README.md` usage sections show the same wrong signatures as `repl.txt`.
- `docs/repl.txt` files carried a stray `@license Apache-2.0.` line as the description; fixed 2026-12-03 (ticket 0131: it is now the routine's JSDoc summary).

- Since ticket 0134, TypeScript resolves each export's `types` to
  `dist/types/` (emitted from the JSDoc by bin/build-types.mjs), not to
  `docs/types/index.d.ts`, so a TypeScript consumer no longer gets these
  signatures. They are still published and still read by people, so the
  problem stands; regenerating them from the same JSDoc (or dropping them in
  favour of dist/types/) would resolve it.
- 2026-12-04 (LAPACK 3.12.1 migration, ticket 0137): `bin/gen_repl_txt.js` (lines 133, 138, 241, 285) writes `Float64Array` for every array and return value, whatever the JSDoc type, so 444 of the 450 complex modules' `repl.txt` list `Float64Array` where the wrapper takes `Complex128Array`. `lib/lapack/zlarf/docs/repl.txt` also listed `offsetTau` and `strideWORK`, which the wrapper does not take; regenerated with `node bin/gen_repl_txt.js lib/lapack/zlarf` (the signature is now right, the types still say `Float64Array`). `lib/lapack/zlarf/docs/types/index.d.ts` still has the stale signature.

## Reproduce

```bash
grep -n '^function' lib/blas/base/ddot/lib/ddot.js; head -2 lib/blas/base/ddot/docs/repl.txt; grep -n 'number' lib/blas/base/ddot/docs/types/index.d.ts | head -1
```

## Progress

- 2026-11-27: `README.md` is fixed. `bin/docs/readme.js` generates every module README from the same model as the API reference site (the JSDoc of `lib/index.js`, the layout wrapper and `ndarray.js`; `spec/<routine>.json`; `examples/index.js`; `data/fortran-routine-docs.json`), and CI runs `npm run readme:check`. The hand-written README prose (intro and notes of 179 modules) moved into the module JSDoc first (`bin/codemod-readme-notes.mjs`).
- Still open: `docs/repl.txt` and `docs/types/index.d.ts` (and `docs/types/test.ts`) show the wrong signatures and nothing generates or checks them. `repl.txt` could come from the same model (`bin/docs/extract.js`); `index.d.ts` needs its types from the JSDoc.
- 2026-12-07 (ticket 0153 work): the `repl.txt` and `index.d.ts` of dbdsqr, zbdsqr and dlasv2 described each routine as "Returns |a| with the sign of b (Fortran SIGN intrinsic)": the first JSDoc block in their strided.js was an orphaned description of a local sign helper. The helpers and orphaned blocks are gone, `repl.txt` was regenerated (`bin/gen_repl_txt.js`) and the `index.d.ts` summaries were replaced by the routines' curated descriptions. Nothing checks either file, so the same kind of drift can hide elsewhere.
