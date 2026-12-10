---
id: 0164
title: Nested accessor closures may exhaust V8's inlining budget in hot routines
status: resolved
area: base
opened: 2026-12-09
resolved: 2026-12-10
---

## Problem

TurboFan inlines a callee of at most 27 bytes of bytecode unconditionally and spends a budget of 920 bytes per optimized function on everything else, hottest call site first; small callees count against it too. A routine that calls a nested helper or accessor closure at many sites can spend the whole budget, so its other calls (`maxnum`/`minnum`, BLAS-level helpers) stay real calls inside hot loops. Nothing measures this, so a routine can be several times slower than it needs to be with no visible cause.

## Evidence

- 2026-12-09 (ticket 0058): `dlasq5` read and wrote `Z` through 1-based accessor closures at 80 call sites. `--trace-turbo-inlining` showed `minnum` (54 bytes) considered at every sweep site and inlined at none; `dlasq1` took 55.5 ms at N = 1000 with `minnum` against 31.7 ms with `Math.min`. Indexing `z` directly in `dlasq2`–`dlasq6` brought `dlasq1` to 18.8 ms with `minnum` (39.1 ms on main before), bit-identical. Details in `docs/nan-minmax.md`, pattern 8 in `docs/performance-patterns.md`.
- 19 other `base.js` files define nested functions; the most are `zlansf` (10), `zhgeqz` (9), `dlansf` (9), `dlaqr2` (4), `dggbal`/`zggbal`/`dsapps` (3), `dlaqr5`, `dlaexc`, `zher`, `zher2` (2). Not yet checked whether any of them is called in a hot loop or starves inlining.

- 2026-12-09: of those 19, nine define 1-based (or RFP) index accessors: `dlaexc` (`tij`, `qij`), `dlansf` (`ap`, `wi`), `dsapps` (`ih`, `iq`, `iv`), `dlaqr0`/`dlaqr4` (`hij`), `dlaqr2` (`hij`, `tij`, `vij`, `zij`), `dtrexc` (`tij`), `dlaqr5` (`sr`, `si`), `zlansf` (`fp`, `wi`). The other ten define helpers that do real work (`checkDeflation`, `findAndPermute`, `finalize`, `colScalar`, ...), too large to inline and outside this ticket. `bin/codemod-inline-accessors.mjs` replaced the nine sets with direct indexing (`const oH = offsetH - strideH1 - strideH2;`, `H[ oH + ( r * strideH1 ) + ( c * strideH2 ) ]`). `bench/bench-accessors-0164.mjs --compare <old lib tree>`, medians of 5 alternating runs, all outputs bit-identical:

  | case | before (ms) | after (ms) | ratio |
  |---|---:|---:|---:|
  | dhseqr schur N=100 | 27.0 | 18.7 | 0.69 |
  | dhseqr schur N=200 | 66.5 | 54.7 | 0.82 |
  | dhseqr schur N=400 | 178.6 | 150.5 | 0.84 |
  | dtrexc last->first N=300 | 0.79 | 0.78 | 0.98 |
  | dlansf all 16 variants N=1000 | 19.6 | 12.0 | 0.61 |
  | zlansf all 16 variants N=500 | 18.7 | 15.1 | 0.81 |
  | dsapps n=10000 kev=40 np=40 | 12.9 | 12.9 | 1.00 |

- 2026-12-10: `dlaqr5` (the bulge-chasing sweep inside `dhseqr`) indexed through module-level `get2d`/`set2d`/`idx2d` at 196 call sites, which the nested-function grep below does not find. `bin/codemod-inline-accessors.mjs` (module-helper mode) replaced them with precomputed 1-based bases (`const bH = oH - sH1 - sH2;`). Against main before this work, medians of 5 alternating runs, outputs bit-identical: `dhseqr` schur N=100 27.1 → 5.0 ms, N=200 67.0 → 30.6 ms, N=400 177.9 → 98.2 ms.
- 2026-12-10: `zlansf`'s value accessor `cab( ii, jj )` (49 sites, two statements, so outside the codemod) and its `cabs` wrapper around `hypot` were inlined by hand: `ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) ); ab = hypot( Av[ ip ], Av[ ip + 1 ] );`. zlansf, all 16 variants, N = 500: 18.7 ms on main, 15.1 ms after `fp`/`wi`, 12.6 ms now; bit-identical.
- 2026-12-10 survey: short functions (at most 4 statements) in every lib/*/*/lib/*.js (4693 files) that do stride or index arithmetic on their arguments. Index helpers that remain:
  - `dsbgst` `idx2( o, s1, s2, i, j )`, 0-based, 192 call sites (156 on A, 36 on B); `zhbgst` the same helper, 88 sites.
  - `zlaqr5` (the sweep inside `zhseqr`) `cget( v, s1, s2, o, i, j )` (30 sites) returns a new `[ re, im ]` array on every call, inside the bulge-chase update loops; `cset( v, s1, s2, o, i, j, re, im )` 36 sites. The allocation likely costs more than the call.
  - Packed-storage offsets `ilow`/`iupp` in `dsptrf` (13), `zsptrf` (9), `zhptrf` (22), and `diagIP` in `dlatps` (4): few calls, outside inner loops; low priority.
  - Not index helpers: about 60 complex modules define `cabs1( v, idx )` / `cabs( v, idx )` value helpers that take an already computed index (one expression, under V8's 27-byte inline limit); `zlanhf` `cabs` has 56 sites like zlansf's `cab` did.
- 2026-12-10: converted `dsbgst`/`zhbgst` `idx2` (codemod, new 0-based mode: `bA` when both index arguments end in ` - 1`, else `oA`) and `zlaqr5` `cget`/`cset` (one-off: `cget` results became `xR`/`xI` scalar snapshots). Medians of 5 against the previous commit, bit-identical: zhseqr schur N=100 26.7 → 17.1 ms, N=200 140.2 → 112.4 ms; dsbgst N=300 ka=12 kb=6 5.89 → 5.62 ms; zhbgst 14.4 → 14.5 ms (no change).
- 2026-12-10: `zlanhf`'s module-level `cabs( v, idx )` (56 sites; a value helper at an index the caller computes, not an index helper) inlined as `hypot( Av[ ip ], Av[ ip + 1 ] )` was 14% *slower* (all 16 variants, N = 500: 12.9 → 14.7 ms, medians of 9, three repeats; without the `ip` temporary, the same). A small self-contained module-level helper already inlines; inlining its body into zlanhf's very large norm functions seems to cost them more than the call did. Kept as is. The packed-offset helpers (`ilow`/`iupp`/`diagIP`) multiply a packed position by at most one stride and add no offset; they are not index helpers by the rule below and are called outside inner loops: not converted.

## Reproduce

```bash
grep -cE "^\t+function [A-Za-z]+\(" lib/*/*/lib/base.js | grep -v ":0" | sort -t: -k2 -rn
node --trace-turbo-inlining <script that calls the routine in a loop> 2>&1 | grep -E "Considering|Inlining .* into"
```

## Resolution

Twelve modules converted to direct indexing in PR rreusser/blahpack#134 (dhseqr 1.8–5.4x, zhseqr 20–36%, dlansf 41%, zlansf 33%, bit-identical). The lint rule `no-index-accessor` (CONVENTIONS X10) now rejects a small straight-line function that computes an array index from strides; it flags all 30 helpers that PR removed (checked against their pre-PR files) and nothing in the current corpus. Value helpers at a caller-computed index (`cabs1`, zlanhf's `cabs`) are allowed: inlining zlanhf's measured 14% slower.
