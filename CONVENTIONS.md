# CONVENTIONS.md — v1

The normative conventions for every module under `lib/`. Each rule has an ID, a
one-line statement, a rationale, and an **enforcer**. Skills and docs cite these
IDs; they don't restate the rules.

Process (`docs/enforcement-architecture.md` §2):

1. **Define** the rule here.
2. **Check** it with an exact enforcer. Prefer a lint rule.
3. **Conform** the corpus.
4. **No exemptions.** If a routine fails, either the rule is missing a real
   subtlety (fix the rule and pin it with a fixture) or the code is wrong (fix
   the code).

A rule with no named enforcer is a defect in this file.

## Enforcer notation

| Tag | Meaning | Gate in CI? |
|---|---|---|
| `lint:<rule>` | ESLint rule in `lint/rules/<rule>/`; always `error` | yes (`npm run test:lint`) |
| `hatch` | `lint/verify-no-escape-hatches.cjs` | yes (`npm run lint:escape-hatches`) |
| `conf:<id>` | `bin/conformance.js` result at **fail** level | yes (`npm run conformance:fast`), except `tests.coverage-*` (needs `--coverage`) |
| `ci:<job>` | another CI step (`package`, `tickets`, `pr-body`, `changelog`, `license`, `test:unit`, `test:exact`, `test:lint-rules`, `typecheck`, `fortran-order`, `quick-returns`, `minmax-static`) | yes |
| `harness:<check>` | property-based harness (`test/harness/`) | per-routine tests only; levels are not gated [ticket 0034] |
| `skill:<file>#<section>` | judgment, applied in review by a skill | no (judgment) |

Marks on an enforcer:
- **(warn)**: the check exists but only warns, so it gates nothing.
- **(unbuilt)**: no check exists yet. These are the worklist for Steps 3–4
  of the architecture plan.
- **(dup)**: a second enforcer for the same rule. It gets deleted in Step 3.

---

## S: Signatures and the three forms

A module states its routine in three places. Two of them are exact projections
of the third:

```
     spec/<routine>.json (generated from the reference Fortran)
                │  authority
                ▼
            base.js  ── offset form
          ┌─────┴──────┐
          ▼            ▼
     strided.js    <routine>.js
     (≡ base.js)   (≡ wrapper projection of base.js)
```

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| S1 | `base.js` params expand the Fortran signature. A 1-D array becomes `x, strideX, offsetX`. A 2-D array becomes `A, strideA1, strideA2, offsetA`. A complex scalar becomes `x, offsetX`. A complex FUNCTION adds `out, offsetOut`, except the level-1 BLAS dot products `zdotc`/`zdotu`, which return a `Complex128` like stdlib's (ruled 2026-11-19). `INFO` is the return value, not a parameter. | Fortran is the authority. | `lint:spec-signature` |
| S2 | Every `stride*`/`offset*` param names an array that really exists (`strideA1`, `offsetA`). On a name collision, a 1-D array takes a trailing `1` (`strideQ21`). | Stride/offset bindings stay legible and checkable. | `lint:spec-signature` |
| S3 | `strided.js` params ≡ `base.js` params, exactly. No renames; nothing added or dropped (workspace included). | `strided.js` is the public offset form. | `lint:spec-signature` |
| S4 | `<routine>.js` params ≡ the wrapper projection of `base.js` (`wrapper( spec )` in `lint/lib/spec.cjs`): 1-D `x, strideX, offsetX` → `x, strideX`; 2-D/banded → `A, LDA`; packed → `AP`; workspace → `WORK`; complex scalar → `x`. | stdlib's BLAS/LAPACK-classic API. | `lint:spec-signature` |
| D1 | `order` (`'row-major'`/`'column-major'`) appears **only** in `<routine>.js`, and only when the routine takes a non-workspace matrix (LD or packed). It is the first param. It never appears in `base.js`/`strided.js`. A Fortran argument literally named `ORDER` (`dstebz`, `dlarrd`: `'block'`/`'entire'`) is not the layout flag and keeps its name. | Two strides already encode the layout. Matches stdlib `dgemm`/`dgemv`/`dlaswp`. | `lint:spec-signature`; `lint:spec-prologue` (layout check) |
| D2 | In the wrapper form, data vectors and index arrays keep a stride. 2-D/banded matrices take `LD<A>`. Packed matrices and workspace take no stride. | stdlib; a stride on caller-owned scratch means nothing. | `lint:spec-signature` |
| D3 | The wrapper form has no `offset*` params. The offset comes from `stride2offset( len, stride )`. | stdlib. | `lint:spec-signature` |
| S5 | No leading-dimension (`LDA`, `ld*`) params in `base.js`/`strided.js`. | Strides replace them. | `lint:spec-signature` |
| S6 | Column-major `<routine>.js` → base strides `(1, LDA)`; row-major → `(LDA, 1)`. | Definition of `order`. | `harness:layout-invariance` |
| S7 | Names are canonical everywhere: `DA → alpha`, `DB → beta`, and the level-1 vectors `DX`/`SX → x`, `DY`/`SY → y`, `DPARAM → param` (unless the alias collides with another argument). Otherwise params keep their Fortran names (case-insensitive). | One name per concept, matching stdlib. | `lint:spec-signature` (names from `spec/<routine>.json`; alias table in `bin/spec-gen/build.cjs`) |
| S8 | `<routine>.js` calls `base.js`, never `strided.js`, unless the routine takes a workspace: then it calls `strided.js` (D5d). `strided.js` calls `base.js`. | One validation layer per entry point; a caller's workspace is validated where the minimum is (W3). | `conf:conventions.routine-calls-base`, `conf:conventions.strided-calls-base`; `lint:wrapper-calls-strided` (D5d) |
| S9 | Every `base(...)` call passes exactly `base.length` args. | Catches argument drift after a signature change. | `conf:base-arity` |
| S10 | Each output scalar (a Fortran out/inout non-array argument other than `INFO`) is its own caller-provided length-1 typed array param (`Float64Array`/`Int32Array`), named after the Fortran argument and in its Fortran position. A complex one is `x, offsetX` (S1). So is a scalar that callers pass as an element of their own array, read or updated in place (`alpha`/`tau` of dlarfg, dlarfgp; `f`, `g`, `c` of zlartg; `b`, `c` of zrotg; the inputs `x`, `y` of zladiv and `tau` of zlarf, zlarz), marked `element` by a spec override with its reason (ruled 2026-11-19). Output scalars are never returned in a result object or packed into a shared `out` array. A CHARACTER output (`EQUED`) is a caller-provided single-element `Array` (ruled 2026-11-19). A scalar index the JS takes 0-based is marked `base: 0` by a spec override (its reference checks are restated 1-based). Reverse-communication (IDO) routines take a leading state object. | JS has no by-reference scalars. One derivable form (from the spec) instead of per-routine result shapes. | `lint:spec-signature` (shape); `lint:spec-jsdoc` (typed-array kind, `@param` type) |
| S11 | Return value: `INFO` (integer) for LAPACK subroutines; the result for FUNCTIONs; otherwise the primary (last) output array (BLAS, stdlib style). An in/out `INFO` (ARPACK) also enters as the param `infoIn`. | stdlib return conventions. | `spec.returns`; `lint:spec-jsdoc` (`@returns`) |
| S12 | Every integer array that holds positions (rows, columns, elements, blocks, pointers into another array: `IPIV`, `JPVT`, `IBLOCK`, `ISPLIT`, `IFAIL`, `ISUPPZ`, `IPNTR`, …) is **0-based**, in and out, internal kernels included. Where the reference stores 0 to mean "none" in such an array (no failure in `IFAIL`/`IFAILL`/`IFAILR`, a free column in `JPVT`'s input), the JS stores **-1**. A negative symmetric-indefinite pivot (a 2-by-2 block) is written `~p` for the 0-based row `p`, which equals the reference's `-(p+1)`. Fortran's 1-based values are converted inside `base.js`; `strided.js` passes them through. **Not** changed: the returned `INFO` keeps the reference's values, 1-based where it names a position (a status code, where 0 already means success); integer arrays that hold no positions (`ISEED`, `IPARAM`, `ISGN`, counts, sizes); scalar index arguments stay 1-based unless a spec override marks one `base: 0` (ticket 0097). The spec records each 0-based index as `base: 0` and each -1 sentinel as `none: -1` (arrays from `INDEX_POSITIONS` in `bin/spec-gen/build.cjs`), and every module README lists them under "Known divergence from the reference implementation" (generated by `bin/docs/extract.js`); each converted module's `DIFFERENCES.md` has an `[INDEXING]` section (ruled 2026-12-10, ticket 0098). | JS indexing, as stdlib (`dgttrf`'s `IPIV`, `dlaswp`'s `k1`/`k2`, `idamax`'s -1 for none); same meaning across both entry points. `INFO` stays a status code: stdlib's `dgttrf` returns its 0-based singular index as `INFO`, so a zero first pivot reads as success. | `lint:spec-index-base` (each `base: 0` index's `@param` says 0-based, never 1-based, and a `none: -1` one mentions -1); `harness:reconstruction` (pivot round-trip); per-module tests compare 0-based outputs with the reference fixture minus 1 (no generic behavioral gate: ticket 0098) |
| S13 | `base.js` honors every array's full addressing. Each element index is computed from the array's own offset, and an array passed to a callee carries strides computed from *its own* strides (never a literal, never another array's) and an offset computed from its own offset. A Fortran `X(1,K), 1` becomes `strideX1`, not `1`. Workspace is D5's. | Any layout the caller describes is honored: row-major, padded, offset, negative stride. A literal stride is a hidden column-major assumption. | `lint:stride-provenance`; `harness:layout-invariance` (`test/harness/spec-layout.js`) |
| S14 | Every value passed between routines, and to stdlib, has the type the callee declares: its JSDoc `@param` type in this repo, and stdlib's own `docs/types/index.d.ts` for stdlib. This covers argument count and kind (`Int32Array` vs `Float64Array` vs `Complex128Array`; an S10 output scalar is a typed array, never a plain `[ 0 ]` or a number). It also covers values compared or used in arithmetic: never an S10 array itself (`4 * n0` coerces a length-1 array to its element only by accident), a boolean stored in a numeric array, or a status code wrapped in an object. No `@ts-ignore`/`@ts-nocheck`/`@ts-expect-error`. | A mistyped value often still runs: a `Uint8Array` stores `false` as `0`, so `=== false` is never true (dseupd), and a wrapped `info` never equals `1` (zgges). Only a gated type check sees these. Strictness is tightened in tickets 0023 and 0067. | `ci:typecheck` (`tsc` in `strict` mode, stdlib imports resolved to stdlib's declarations; array types are stdlib's; each option parameter is the literal union of the values its spec accepts, generated by `lint:spec-jsdoc`); `ci:typecheck:callers` (benchmarks and examples, as callers of the public API, against the same declarations: argument count, array types, option strings, `routine.strided( … )` through `index.js`'s typed export; tests are ticket 0095); `ci:test:lint-rules` (`lint/typecheck-config.test.cjs` pins every tightened flag and alias); `hatch` (suppressions) |
| S15 | A module's ndarray-object form, `lib/ndarray.js` (subpath `./<pkg>/<routine>/ndarray`), is generated from its spec by `bin/gen-ndarray.mjs` and never edited by hand. It takes stdlib ndarrays (typed with `@stdlib/types/ndarray`), reads dimensions from their shapes, passes each array's own data, strides and offset to `strided.js` without copying, allocates pure outputs (or takes them in `out`) and workspace (through `lib/workspace.js`, D5e), and returns every result. Its results are `info`, the output scalars, and each non-`in`, non-workspace array that holds a documented result on exit, whether `intent: out` or `inout` (an in/out array is the object the caller passed). An array whose exit contents the reference leaves unspecified ("destroyed", "has been overwritten") is scratch and never returned; one that is scratch only for some flags (`dsyev`'s `A` without eigenvectors, `dgesvd`'s `A` unless `'overwrite'`) is present exactly when the flags make it a result. A routine that returns INFO returns `{ info, …scalars, …arrays }`, keyed by spec name; one that returns a value returns it; one that returns an array returns that ndarray when it is the only result array, else the object. Banded, packed, RFP and reverse-communication routines, and the shapes the generator reports, get none. | One spec, so the form cannot drift from the others; stdlib users pass their arrays as they are, with type checking. Whether Fortran allocates a result (`out`) or reuses an input for it (`inout`) is a storage detail, so it does not decide what a caller can unpack; scratch has no public use, so it is not offered as one. | result shape (unbuilt) [ticket 0154]; `ci:lint` (`node bin/gen-ndarray.mjs --check`: every form and its `test/test.ndarray.js` match the spec); `test/harness/ndarray-form.js` (each form agrees with the layout wrapper: bit for bit on column-major views with padded strides and offsets, to rounding on row-major ones; ticket 0111); `npm run typecheck:callers` (`types/callers/ndarray-forms.js`: stdlib ndarrays type-check against the forms, wrong dtypes do not) |

## W: Workspace

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| D4 | `base.js`/`strided.js` never allocate a problem-sized workspace. The caller owns it, and `base.js` takes every Fortran workspace array (`WORK`, `RWORK`, `IWORK`, `BWORK`, `SWORK`) as a parameter. | Drivers reuse one buffer across callees; no hidden allocation. | `lint:no-internal-workspace-alloc`; `conf:workspace.caller-provided`; `conf:workspace.no-internal-alloc` (dup) [ticket 0031] |
| D5a | The workspace **offset** is honored by `base.js` and forwarded to callees, never replaced by a literal `0`. | Drivers sub-allocate one buffer by offset (`zggevx` → `ztgevc`). | `lint:workspace-addressing-honored` |
| D5b | The workspace **stride** is unit-only. `strided.js` throws `RangeError` unless it is `1`, except where `base.js` really honors it (a `WORK` that is a documented output, e.g. `dlasd5`). A stride is never silently ignored. | Supported ⇒ honored; unsupported ⇒ rejected. | `lint:workspace-addressing-honored`; `harness:unitStride` (offset varies, outputs bit-identical) |
| D5c | `<routine>.js` takes workspace with no stride. It **must** accept `null` and then allocate a sufficient workspace, passing `WORK, 1, 0` to `strided.js` (D5d). | Convenience lives in the wrapper only. | `lint:spec-signature` (no stride); `lint:spec-jsdoc` (`(T\|null)`); `conf:work-autoalloc` (null branch); `ci:replay` (`bin/wrapper-replay.mjs --changed --check`: every recorded valid strided.js call replayed with `WORK = null` must match up to rounding; tickets 0065, 0072); `ci:workspace` (`bin/workspace-guard.mjs --changed --check`: each changed module's own tests rerun with every null-allocated workspace forced to `null` and sentinel-guarded; a write past the allocation fails. A wrapper whose tests never reach the null branch is reported, not failed: ticket 0063) |
| D5d | A `<routine>.js` whose routine takes a workspace calls the default export of `strided.js`, not of `base.js`, with the arguments it would pass `base.js`: the wrapper validates a caller's workspace by calling strided.js. Named helpers `base.js` exports (`computeOptimalWorkSize`, to size the `null` allocation) may still be imported. | One layer validates. A caller's WORK shorter than the minimum must throw (W3) through the wrapper too; a wrapper that calls `base.js` hands it to the algorithm, which drops the writes past the end and returns NaN (ticket 0077). | `lint:wrapper-calls-strided` (fix: `bin/codemod-wrapper-strided.mjs`); `ci:wrapper-replay` (`short-work`: every recorded call replayed through the wrapper with each workspace one element shorter than the minimum `strided.js` demands must throw `RangeError`; skipped where that minimum is 0) |
| D5e | The `null` allocation of D5c lives in the module's `lib/workspace.js`: one default-exported `workspace( …params )` holding the wrapper's null branches, returning `{ <workspace>: array }`; the wrapper calls it (`( { WORK } = workspace( … ) );`) and allocates nothing itself. Its parameters are wrapper parameters only, so every entry point that accepts a `null` workspace (the ndarray-object form, docs/ndarray-layer.md step 5b) allocates the same sizes. | One sizing rule per routine, however many entry points accept `null`. | `ci:lint` (`node bin/codemod-workspace-helper.mjs --check`: no layout wrapper keeps a top-level null branch; fix: `--all`); `conf:work-autoalloc` and the D5c checks read `lib/workspace.js` too |
| W1 | No workspace-length param (`LWORK`, `LRWORK`, `LIWORK`, …): a typed array carries `.length`. ARPACK's `LWORKL` is the one exception. It is a Fortran *partition size* of `workl`, not an allocation query. | Redundant, and invites mismatch. | `lint:no-lwork-param`; `conf:workspace.naming` (dup, lwork half) [ticket 0031] |
| W2 | Workspace stride/offset names use stdlib camel case: `strideWork`, `offsetWork`, `strideIWork`, `offsetRWork`. Never `strideWORK`. The array keeps its Fortran name (`WORK`, `IWORK`). | stdlib naming. | `conf:workspace.naming` |
| W3 | `strided.js` checks the workspace length and throws `RangeError` when it's too small: `WORK.length - offsetWork < required`, where `required` is the reference's minimum: the smallest length at which neither the routine nor any callee rejects the call (dggsvd3 checks only `LWORK >= 1`; its DGGSVP3 needs more), or the extent the reference declares (on every path, those that never reference the workspace too). Zero-dimension quick returns come **before** that check: when a dimension is 0 the JS may accept less than the reference's minimum (by returning early or in `base.js`), never demand more. | A short buffer must fail loudly, not read past the end. Empty problems need no workspace, and a valid call must not be rejected. | `lint:workspace-length-guard` (every workspace whose spec `minLength.js` is known has a guard that throws `RangeError`, and no `return` follows the first guard but the call of `base.js`; every guard on a spec workspace throws `format( 'invalid argument. <NAME> array must have at least %d elements from offset %d. Provided length: %d.', min, offset, length )`, the message `ci:wrapper-replay`'s `min-work` and `short-work` read the minimum from; fix: `bin/codemod-workspace-guard.mjs`); `conf:work-assert`, `conf:work-assert.early-return-order` (the same for `WORK`, by text) (dup) [ticket 0031]; `ci:workspace-minimum` (`bin/workspace-minimum.mjs --all --check`: each row of `data/fortran-lwmin.json`, the reference's minimum over the `ci:workspace-optimum` grid for every workspace with a length argument (the smallest `LWORK`/`LRWORK`/`LIWORK` that neither it nor a callee rejects and past which it writes nothing, on zero, seeded random and rank-deficient random data; a sampled lower bound: reads past it, and paths only structured input reaches, are not seen) and every declared extent (`RWORK( 8*N )`), recorded by `bin/gen-lwmin.mjs` and kept in step with the specs by `ci:lwmin-check`, is replayed through `strided.js` with `base.js` stopped: a `RangeError` at the minimum (too high, at a zero dimension too) or reaching `base.js` at the minimum − 1 (too low) fails; accepting less at a zero dimension is reported, not failed; accepting less than a declared extent at non-zero dimensions fails, on paths that never reference the workspace too); `harness:assertWorkspaceSufficient` (the advertised minimum suffices, where a test calls it); `ci:wrapper-replay` (`min-work`: every recorded call replayed with each workspace at the minimum `strided.js` demands must give the same results) [ticket 0106] |
| W4 | In z/c routines, a complex workspace allocated by the wrapper is a `Complex128Array`/`Complex64Array`, unless `base.js` documents a `Float64Array`. | Matches the Fortran type; `reinterpret` works on it. | `conf:workspace.complex-workspace-type` |
| W5 | The required workspace size is documented in the `@param` JSDoc. | Replaces LWORK queries. | sizes: `spec` `minLength`; `ci:workspace-minimum` (W3: checks the size `strided.js` enforces against the reference's, not the JSDoc text); JSDoc text (unbuilt) [ticket 0086] |
| W6 | Where the reference picks its path from LWORK after its argument checks (a block size shrunk to fit, an unblocked fallback, an algorithm chosen by the space it has), `base.js` does the same from the workspace it is given: `Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) )`. `strided.js` then demands only the reference's minimum, and the wrapper's `null` allocation gives the reference's optimum. A base.js never partitions WORK on a fixed block size the reference would shrink. | Callers size WORK by the reference's minimums (DGEEV: 4N); a callee that always blocks at NB = 32 overruns them past the blocking threshold, where tests rarely go, and a typed array drops the writes silently (ticket 0100). | `lint:workspace-adaptive` (spec `adaptive`, generated from the reference: base.js must read that workspace's `.length`); `ci:workspace-optimum` (`bin/workspace-optimum.mjs --all --check`: each row of `data/fortran-lwkopt.json`, the reference's LWORK = -1 optimum over a grid of dimensions and options, recorded by `bin/gen-lwkopt.mjs` and kept in step with the specs by `ci:lwkopt-check`, is replayed through the wrapper with every workspace `null`; an allocation below the optimum fails; ticket 0103) |

## V: Argument validation

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| V1 | Public entry points (`strided.js`, `<routine>.js`) reject what the reference rejects (its `INFO = -k` checks), with `TypeError` for options and `RangeError` for numbers. They also reject any string outside an input option's type when the reference does not check that option: the reference reads such an option as "this letter, else the remaining case", and a JS string has no letter. | Supported ⇒ honored, unsupported ⇒ rejected, with Fortran as the arbiter. A plain-JS caller has no `tsc`, so without the option check a typo silently takes the remaining case (`dlansf( 'one_norm', … )` returned 0; ticket 0092). | `lint:spec-prologue` (generated from the spec's checks, plus an enum check over the type's values for every input option the spec has no translated check for); `ci:test:lint-rules` (`lint/typecheck-config.test.cjs`: every input option has a runtime check over exactly its type's values) |
| V2 | `base.js` does no argument validation and imports no validators. | Validate once, at the boundary. Internal callers pass known-good args. | `conf:conventions.base-no-param-validation` (warn) [ticket 0024] |
| V3 | Each option param is validated, and accepts exactly the values the reference accepts. `strided.js` and `<routine>.js` accept the same set. | No silently-misread flags. | `lint:spec-prologue` |
| V4 | Dimension params (`M`, `N`, `K`, `nrhs`, …) are checked `≥ 0` with `RangeError` in both entry points. | Reference `INFO` checks. | `lint:spec-prologue` |
| V5 | `<routine>.js` checks leading dimensions exactly as the reference does (column-major: `LDA < max(1, rows)`; row-major uses columns). Any other LD bound follows V11. | Reference-derived; no invented constraints. | `lint:spec-prologue` (row-major bound: `spec` `rowMajor`); `harness:assertLeadingDimGuard` (output-inclusive extent) |
| V6 | `<routine>.js` validates `order` with `isLayout` (`TypeError`, "First argument must be a valid order") whenever it takes `order` (D1). | stdlib. | `lint:spec-prologue` |
| V7 | A vector stride is rejected (`RangeError`) when it is zero exactly where the reference rejects `INCX = 0` (level-2/3 BLAS). Matrix strides are not checked. | V1 applied to strides. | `lint:spec-prologue` (`nonzero` checks on INC arguments) |
| V8 | Error messages use stdlib wording through `format()`: `'invalid argument. <Ordinal> argument must be <constraint>. Value: \`%s\`.'`. No string concatenation. | One message catalog (Message DB, §2). | `lint:spec-messages` |
| V9 | Validators come from stdlib assert packages, bound to their package name: `isLayout`, `isTransposeOperation`, `isMatrixTriangle`, `isOperationSide`, `isDiagonalType`. Use `isTransposeOperation`, not `isMatrixTranspose`. Options without a stdlib helper use an explicit whitelist. | stdlib is moving off `isMatrixTranspose`; one binding name per package. | `lint:spec-prologue` (generated validators) |
| V10 | Quick returns are written in `base.js`, mirroring the Fortran. `strided.js` may repeat a zero-dimension quick return, and must if it checks workspace (W3): at a zero dimension it may accept less workspace than the reference's minimum, never demand more. | Fortran faithfulness; empty problems must not fail the workspace check. | `ci:quick-returns` (`bin/quick-returns.mjs --check`: every `base.js` early return that tests a size the reference never returns on has a recorded review in `test/quick-returns.reviewed.json`); `conf:work-assert.early-return-order`; `conf:implementation.strided-early-return` (warn) [ticket 0024] |
| V11 | Every other leading-dimension bound `<routine>.js` throws on (one the reference does not check) is `LDX < max(1, R)`. R is the array's `rows` from the spec (column-major) or its `cols` (row-major), and one bound covers both layouts only when they are equal. A bound the spec cannot state (no extent, or one that depends on an option) is not checked. | No invented constraints: scaffold defaults such as `max(1, N)` rejected valid band and blocked-reflector calls (`dlangb`, `dlarfb_gett`) or accepted too-small ones (ticket 0087). | `lint:spec-ld-bounds`; option-dependent extents are not in the spec [ticket 0088] |

## N: Names, strings, and imports

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| N1 | Option params take long-form stdlib strings: `'no-transpose'`/`'transpose'`/`'conjugate-transpose'`, `'upper'`/`'lower'`/`'all'`, `'left'`/`'right'`, `'unit'`/`'non-unit'`, `'row-major'`/`'column-major'`, and the other canonical values in [Appendix A](#appendix-a-canonical-option-strings). Never single-char codes in code, tests, examples, or benchmarks. | stdlib public API. | `conf:strings.no-single-char-code`, `conf:scaffold-noise.no-single-char-in-examples` |
| N2 | d-prefix (real) routines never use `'conjugate-transpose'`. | It is meaningless for real data. | `lint:no-dprefix-conjugate-transpose`; `conf:strings.no-dprefix-conjtrans` (dup) [ticket 0031] |
| N3 | Single-char flag values in `@param` text are backticked. | Doc consistency. | `lint:jsdoc-backtick-params`; `conf:strings.no-single-char-param` (dup) [ticket 0031] |
| N4 | ESM only: `import … from '…/lib/index.js'` (deep path to stdlib packages and to `../../<dep>/lib/base.js` for internal deps), `export default`. Use `const`/`let`, never `var`, and never `require()`. | The codebase is ESM. | (unbuilt; Step 4 ESM-style rule) [ticket 0032] |
| N5 | Fortran-only spellings (`LDA`, `INCX`, `LDZ`, …) don't appear in `base.js` JSDoc. | The JS form has strides, not LDs. | `conf:jsdoc.no-stale-fortran` |
| N6 | Local names and comments are meaningful and faithful to the Fortran's variables. | Readability; reviewability against the reference. | `skill:blahpack-translate#naming-and-comments` |
| N8 | One vocabulary per option: the strings `strided.js` and `<routine>.js` validate are exactly the strings `base.js` dispatches on. Validators are positive whitelists of every legal value. No translation tables (`*_MAP`) and no aliases. A new option reuses its sister routine's canonical values (Appendix A), or picks the most specific name (`'all-columns'` over `'all'`). | A validator/base mismatch passes validation and then takes a wrong branch silently (dgesvd, dorgbr, dormbr, dlascl). | `lint:spec-prologue` (both entry points validate the spec's Appendix A set); `ci:typecheck` (every option parameter is typed as the literal union of the values its spec accepts, by `lint:spec-jsdoc`, so a `base.js` comparison with, or a call passing, any other string fails); `conf:scaffold-noise.no-wrapper-string-map` (dead: matches only `var`) [ticket 0025] |
| N7 | stdlib `max`/`min` take exactly two args. | The stdlib functions are binary; a third arg is silently dropped. | `lint:no-nary-stdlib-minmax` |

## C: Complex (z/c-prefix)

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| C1 | Complex arrays cross the API as `Complex128Array` (`Complex64Array` for c). Strides and offsets are in **complex elements**. | stdlib. | `lint:spec-jsdoc` (`@param` types) |
| C2 | `base.js` indexes complex data through `reinterpret()` Float64 views. Strides and offsets are doubled once, at the top. | Fast, allocation-free access. | `lint:z-prefix-reinterpret`; `conf:complex.reinterpret` (dup) [ticket 0031] |
| C3 | Complex division, `abs`, and `sqrt` go through `lib/cmplx.js` (`cmplx.div`, `cmplx.abs`, `cmplx.abs1At`, …). They are never inlined. Mul/add/conj may be inlined. | Inline forms overflow/underflow where the robust algorithms don't. | `conf:complex.no-inline-division` (warn); `skill:blahpack-translate#complex-arithmetic` [ticket 0024] |
| C4 | Complex scalar params are `Complex128`, read with `real()`/`imag()`. | stdlib. | `lint:spec-signature` (shape); `lint:spec-jsdoc` (type) |
| C5 | Hermitian vs symmetric, conj vs no-conj, `zrot`'s complex sine: follow the Fortran exactly. | Silent wrong answers otherwise. | `skill:blahpack-translate#complex-arithmetic`; `harness:reconstruction` |
| C6 | Mixed real/complex arithmetic, a DOUBLE PRECISION (or INTEGER) times or divided into a COMPLEX*16 value, goes through `lib/mixed.js`: `mixed.rmulRe`/`rmulIm` for `r*z`, `mixed.rdivRe`/`rdivIm` for `z/d`, never `cmplx.divTo( ..., d, 0.0 )` or a componentwise formula. `lib/mixed.js` is componentwise (the default); the reference-exact mode (`node --import ./bin/exact-mode.mjs`, `npm run test:exact`) loads `lib/mixed-exact.js`, gfortran's full complex operation with `( r, +0 )`, in its place. `data/fortran-mixed-arith.json` lists every reference site. | gfortran's form and the componentwise one give the same bits for every nonzero result; they differ in the sign of a zero part and in Inf against NaN, which costs 6 to 27% in rotation loops (docs/optimization-policy.md, "Three verification tiers"). Routing every site through one module keeps the reference-exact mode reachable and the choice in one place. | `ci:test:exact` (the suite against `lib/mixed-exact.js`); every site routed and a lint rule (unbuilt) [ticket 0152] |

## F: Files and module surface

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| F1 | Every module has the full stdlib file set: `package.json`, `README.md`, `lib/{index,base,strided,<routine>}.js` (no `main.js`; ticket 0124), `test/{test,test.strided,test.<routine>}.js`, `docs/types/{index.d.ts,test.ts}`, `docs/repl.txt`, `examples/index.js`, `benchmark/{benchmark,benchmark.strided}.js`, `LEARNINGS.md` (or `.integrated.md`). | The stdlib package layout. | `conf:file-structure.all-files` |
| F2 | `package.json` is valid and has `name`, `description`, `license`, and `keywords`. | Packaging. | `conf:file-structure.package-fields` |
| F3 | `index.js` imports `<routine>.js` and `strided.js`, attaches `.strided` with `setReadOnly`, default-exports the routine typed with what it attaches (`/** @type {typeof <routine> & { strided: typeof strided }} */`), and exports `strided` by name. There is no `main.js`: stdlib keeps one because its `index.js` chooses a native addon, and there are no native addons here (ticket 0124). | One file per module surface; nothing to choose between. | `lint:module-exports`; `conf:conventions.index-imports-both`; `conf:conventions.index-setreadonly`; `conf:file-structure.no-forbidden-files` (fix: `bin/codemod-fold-main.mjs`) |
| F4 | Every file credits this project under MIT. A module's `lib/*.js` and `docs/types/*` carry the header (`@license MIT`, "Copyright (c) 2026 Ricky Reusser.", the reference package's derived-from notice); any other file with a license header carries the same one; a module's `package.json` names this project as `author`, `repository`, `homepage` and `bugs`, with `license` MIT. No file says `@license` anything else or credits another holder, except another author's code listed in `VENDORED` in `bin/codemod-license.mjs`. | The project owns its code; files scaffolded from stdlib's template once carried stdlib's Apache-2.0 header and authorship (ticket 0131). | `ci:license` (`node bin/codemod-license.mjs --check`) |
| F5 | Every `lib/*.js` parses (`node --check`). | Basic hygiene. | `conf:syntax.lib-parse` |
| F6 | Root `index.js` and `package.json` `exports`/`files` are generated by `bin/gen-exports.js` and committed in sync. | Generated, never hand-edited. | `ci:package` |
| F7 | Modules mirror their reference's package: `lib/<blas|lapack|arpack>/<routine>`. | Provenance. | (unbuilt; path ↔ `data/` package check) [ticket 0032] |

## J: JSDoc

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| J1 | `base.js` is `@private`; `strided.js` is not. | `strided.js` is public; `base.js` is internal. | `conf:implementation.strided-not-private`; `conf:implementation.base-is-private` (warn) [ticket 0024] |
| J2 | Public functions document `@param`, `@returns`, and one `@throws` per validation. | stdlib docs. | `lint:spec-jsdoc` |
| J3 | `base.js` and `strided.js` carry a runnable `@example`. | stdlib docs; the API reference shows examples verbatim. | `conf:jsdoc.base-example`, `conf:jsdoc.strided-example` (warn; 1,716 missing); `node bin/docs/run-examples.js` runs every `@example` (not gated: ticket 0086) [ticket 0024] |
| J4 | No scaffold noise: no `TODO` in `@param`, `{TODO}`, `@returns {*}`, `,.` typos, stray `//` copyright lines, "not yet implemented" stubs, or comments in drafting voice ("Let me redo", "Actually,", "Wait -"). | Leftover scaffold reads as documentation. | `lint:no-todo-params`, `lint:no-stub-wrappers`, `lint:no-draft-remnants`, `conf:scaffold-noise.*`, `conf:scaffolding.no-stub-wrappers` (dup) [ticket 0031] |
| J5 | No `TODO` in `base.js`, `README.md`, or examples. An uncoverable branch gets a plain comment saying why (e.g. `// Unreachable for finite input: …`). Known divergences from the reference go in `DIFFERENCES.md` or a ticket. | TODOs rot; the gate rejects them. | `conf:scaffolding.no-todo-base`, `conf:scaffolding.no-todo-readme`, `conf:scaffolding.examples-filled`, `conf:scaffolding.index-example` |
| J6 | The exported function (and `lib/index.js`, when it has a module JSDoc) opens with a complete summary sentence: present, ending in a period, not cut off mid-statement (`…operations:.`, `…using the.`, `A := alpha.`, a sentence the reference goes on into a formula), no Fortran `*` mangled into `_` in the description, and no `@license` tag in its place. | The API reference uses it as the routine summary in listings, search and `llms.txt`. | `lint:jsdoc-summary` |
| J7 | Every `@param` of the exported function says more than the parameter's name. | A reader of the reference learns nothing from `N - N`. | `lint:jsdoc-param-description` |
| J8 | `@example` code is ESM (`import`), never `require`, and imports the routine by its public path (`@rreusser/blahpack/<pkg>/<routine>`). | The package is `"type": "module"`; a copied `require` example fails. | `lint:jsdoc-example-esm` |
| J9 | `examples/index.js` is a valid, meaningful use of the routine that runs to completion: real inputs the routine accepts (a factorization before a solve, an SPD matrix for a Cholesky), arrays of the declared kind, and calls that match the current signature. | It is the first code a user copies. 332 of 912 examples threw, and 121 more ran but made invalid calls (tickets 0041, 0094). | `ci:examples` (`bin/examples-smoke.sh` runs every example); `ci:typecheck:callers` (every call type-checks) |

## T: Tests and validation

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| T1 | Fixtures come from the reference Fortran (`test/fortran/test_<r>.f90` → `test/fixtures/<r>.jsonl`). The JS must reproduce them, **including pivots and tie-breaks**. A difference is a bug, not a tolerance, unless a considered divergence (X8) documented by the routine or a kernel it calls is the cause; then the test compares at that divergence's tier and says so. The one exception is a non-unique, ill-conditioned output (rank-deficient QR, GSVD, near-tied eigenvectors), where the test compares the invariant and says why. Mixed real/complex arithmetic is componentwise by default (C6): a fixture that differs only there is matched bit for bit in the reference-exact mode, by value in the default (`assertReference`, `test/harness/exact.js`), or, where a signed zero selects another valid result, in the reference-exact mode only (`EXACT_ONLY`). | Fortran is the correctness baseline. | `ci:test:unit`; `ci:test:exact`; `lint:no-unit-floor-tolerance` (no `Math.max( Math.abs( expected ), 1 )` denominator, which leaves outputs below 1 unchecked; ticket 0145) |
| T2 | Tests assert something meaningful: more than 2 assertions, no `assert.fail('TODO')` markers, no always-true asserts. | Vacuous tests inflate coverage. | `conf:tests.assertion-count`, `conf:scaffolding.no-assert-fail`, `conf:tests.no-scaffold-markers` (dup); always-true (unbuilt) [ticket 0031, ticket 0032] |
| T2a | A test comparison fails on NaN: a failure is guarded by the negated passing condition (`if ( !( err <= tol ) ) { throw … }`) or the passing condition is asserted (`assert.ok( err <= tol )`), never by `if ( err > tol )`, `return false` on `err >= tol`, or `assert.ok( !( err > tol ) )`. | Every ordered comparison with NaN is false, so "fail when the error is too big" passes a NaN result: zsyr's fixture tests passed on an all-NaN A (ticket 0093). | `lint:no-nan-blind-comparison` (module tests and `test/harness/`; ticket 0081) |
| T2b | Test files (`lib/**/test/**`, `test/harness/**`) parse and lint clean under the test rule set: no undefined names, no unused bindings, no duplicate keys, no unreachable code, no self-comparison (`Number.isNaN( x )`, not `x !== x`). | Tests were unlinted, so dead imports, dead helpers and stale directives accumulated unseen (ticket 0081). | `ci:test:lint` (`bin/lint.sh`: the test block of `eslint.config.cjs`, parsed by espree 10 for JSON import attributes) |
| T3 | `test.strided.js` exercises `strided.js` (not `base.js`), including each `TypeError`/`RangeError` path. `test.<routine>.js` exercises the wrapper and both `order`s. | Validation must be tested where it lives. | `ci:replay` (`bin/wrapper-replay.mjs --changed --check`: every recorded valid strided.js call replayed through the wrapper in both orders, with `WORK = null` and at zero size must agree with strided.js; every validation statement must throw its error; every vector length the wrapper assumes must match the spec and cover what the call touches); `ci:coverage` (`bin/coverage.mjs --changed --check`, the replay counted: `<routine>.js` and `strided.js` of every changed module 100% line- and branch-covered, so both `order`s, every `WORK = null` allocation and every validation throw run; unchanged modules below it: ticket 0069); `conf:scaffold-noise.strided-test-routes-through-validator` (dead: matches only `require(`) [ticket 0025] |
| T4 | Coverage, per file, by the module's own tests: `base.js` ≥ 90% lines and ≥ 85% branches; `<routine>.js` and `strided.js` 100% lines and branches. | Floor on untested code. The wrapper is measured separately because correctness tests bypass it (ticket 0060). A line counts as covered once it runs; T4a checks that a test checks it. | `ci:coverage` (`bin/coverage.mjs --changed --check`; unchanged modules below the floor: ticket 0069); `conf:tests.coverage-line`, `conf:tests.coverage-branch` (same measurement, under `--coverage`) |
| T4a | Every `base.js` line a change adds or edits is checked by a test, not only run: each value mutant there (`e - 1`→`e`, `e + 1`→`e`, a call's count argument one short, `<`↔`<=`, `>`↔`>=`, an assignment or call deleted from a branch) fails one of the module's own tests, or is a proven equivalence in `test/value-mutants.equivalent.json`. | Coverage counts a line a test runs whether or not it checks the result: zlahef's off-by-one row max (ticket 0108) and dgges's unscaled S (ticket 0022) were fully covered (ticket 0093). | `ci:value-mutants` (`bin/value-mutants.mjs --changed --check`: mutants on the changed lines of every changed module's `base.js`; survivors in unchanged code: ticket 0110) |
| T5 | No skipped/only/todo tests (except `{ 'skip': EXACT_ONLY }`, a test of reference-exact arithmetic that runs in `ci:test:exact`; C6), no `continue-on-error`, no baselines or allowlists (the `break-mutants`/`value-mutants` equivalence files hold proofs, not tolerated survivors), no `eslint-disable` of `blahpack/` rules. | No escape hatches. | `hatch`; `conf:lint.eslint-disable-whitelist` |
| T6 | CI code never reads the vendored Fortran under `data/`. It reads the committed caches (`data/fortran-signatures.json`). | CI has no sources; skipping silently is the failure mode. | `ci:test:lint-rules` (`lint/no-fortran-source.test.cjs`) |
| T7 | A routine is **correct** iff its spec exists, every lint rule passes, its fixtures pass, and its harness level is ≥ **L3** (layout-fuzzed, bit-exact). | §2 definition of done. | `harness:validation-level` (`node bin/validation-level.js`; not gated) [ticket 0034] |
| T8 | Every bug the harness catches gets a `test/harness/LEARNINGS.md` entry (seed, dtype, scheme, flags, dims, root cause, bug class, where else it may hide) with the fix. | The learning outlives the fix. | `skill:blahpack-validate` (Step 7) |
| T9 | Harness tests build storage through the harness schemes, never by hand. | Poisoning and layout fuzzing need it. | `skill:blahpack-validate` |

## X: Translation faithfulness (judgment)

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| X1 | `base.js` is a faithful translation: same algorithm, same branch structure, same special-value behavior, same floating-point operation order. A departure is allowed only as a considered divergence (X8; mixed real/complex arithmetic: C6). | Bit-level agreement with the reference (T1) is the default. | `ci:fortran-order` (`bin/fortran-order.mjs --check`: every Fortran statement whose operation order a translation can get wrong, a floating-point `X = X ± A ± B`, a complex product after the first term of a sum, `A*X**k` or a variable exponent, has a recorded review of its JS in `test/fortran-order.reviewed.json`; `docs/fortran-evaluation-order.md`; ticket 0161); `skill:blahpack-translate#faithfulness` |
| X2 | GOTOs are restructured into loops/labeled blocks without changing control flow. A `GO TO` out of a loop is a `break` only when nothing sits between the loop end and its label. | No semantic drift. The `break`-runs-skipped-code bug was found in 11 routines, all fully line-covered. | `ci:mutants` (`bin/break-mutants.mjs --changed --check`: in every changed module, each early loop exit is pinned by a test or a proven equivalence; untriaged survivors in unchanged modules: ticket 0045); `skill:blahpack-translate#goto-restructuring` (patterns: `docs/goto-patterns.md`; inventory: `bin/goto-exits.py`) |
| X3 | `ILAENV`, `IPARMQ` and `IEEECK` are translated as ordinary modules, and `base.js` takes every tuning value (NB, NX, NBMIN, NMIN, NWR, NSR, ...) from `ilaenv` with the reference's arguments, never a copied constant. `XERBLA` is not translated; public entry points throw (V1). XBLAS (`*_x`) routines are not translated. | Copied constants drifted from the reference (crossover 0 for 128, NMIN 12 for 75), so routines took other paths than the reference at some sizes, invisibly to property tests (ticket 0049). | `lint:tuning-from-ilaenv` (spec `tuning`, generated from the reference's ILAENV/IPARMQ calls) |
| X4 | `DLAMCH` constants are hoisted to module scope. `DLAMCH('S')` is the smallest *normal* (`2.2e-308`), never `Number.MIN_VALUE`. The epsilon is the one the reference queries: `'E'` is `dlamch( 'epsilon' )` (2^-53), `'P'` is `dlamch( 'precision' )` (2^-52). `dlamch` takes only canonical `cmach` values. A constant derived from epsilon is written as its formula, not its value. | Correct constants; no per-call cost. A wrong epsilon moves every threshold by 2x, invisibly to residual tests. | `conf:machine-constants`; `ci:typecheck` (`cmach` values); `skill:blahpack-translate#fortran-idioms` |
| X5 | Optimizations follow `docs/optimization-policy.md`: measured, faithful in behavior, with provenance; one that changes results is a divergence under X8. Unit-stride specializations are not ported by default; add one only as a measured optimization. | Speed without silent divergence. | `skill:blahpack-translate#performance` |
| X6 | A module that deviates from the reference documents the deviation in `DIFFERENCES.md`. | Divergence is visible. | `skill:blahpack-review` |
| X7 | Dependencies are called through their `base.js` with offset-form args. Callee calling-convention surprises are in `docs/dependency-conventions.md`. | One internal ABI. | `conf:base-arity` (arity); `skill:blahpack-translate#dependencies` |
| X8 | **Match the reference by default; diverge only for a considered reason.** Results are bit-identical to the reference unless a divergence earns its place, and it does only when all of these hold. (a) It buys a gain in performance or accuracy that is measured (benchmarks at small and large sizes) or shown (an error bound, a test on hard inputs), not merely plausible. (b) Matching instead would cost more than a little: as a rough guide, more than a few percent at large sizes or about 25% at small ones. A match whose cost persists at large sizes is first optimized (out-of-line corner cases, inlining, monomorphic call sites) before it is given up. (c) It changes rounding only, never behavior: the branch taken, quick returns, zero skips, pivots and tie-breaks, `info`, workspace use, and how Inf, NaN and signed zeros propagate stay the reference's, apart from what the rounding itself moves (an intermediate overflow). C6's value-identical tier is the one standing exception. (d) The reference survives as an oracle that checks the divergent code: a `bench/<r>-opt/variants/v0-reference.js` gate or an exact test mode. (e) The module says what differs, why, the gain, and which cases still match: in its README (`lib/index.js` `## Notes`, "Known divergence from the reference implementation") and in `DIFFERENCES.md` (X6). Never make results less accurate, or more than slightly slower, only to match a reference that was not written for this setting (a naive left-to-right sum, an order tuned for another machine). | The library's claim is a faithful translation in which every departure is deliberate, measured and written down. Identity keeps the Fortran a usable oracle, so it is the default; but the reference was not written for JavaScript or always for accuracy, and copying its weaknesses at real cost serves no caller. | `skill:blahpack-review#faithfulness`; `skill:blahpack-translate#faithfulness`; behavior (c): `ci:test:unit`, `ci:test:exact` (fixtures with Inf, NaN and signed zeros) |
| X9 | A floating-point MAX or MIN is `maxnum`/`minnum` from `lib/util.js`, which return the other argument when one is NaN (IEEE 754 maxNum/minNum, C `fmax`/`fmin`). `Math.max`/`Math.min`, which return NaN, are kept only where every argument is an integer (dimensions, indices, workspace sizes). The one exception is a hot loop where the helper is measurably slower (X8 (a), (b)): that site keeps the builtin, is listed with its benchmark in `test/minmax-builtin.json`, and the module's README notes the divergence. | Fortran leaves MAX and MIN with a NaN argument to the processor, and gfortran to its optimizer, which on the platform that produces the fixtures (arm64) compiles nearly every one to `fmaxnm`/`fminnm`. One rule for the whole library matches that, and keeps NaN in an input from poisoning a tolerance or a norm: with `Math.max`, `dbdsqr` looped forever on an input the reference finishes (ticket 0058). The few sites where gfortran's optimizer folds the MAX away follow the rule too (docs/nan-minmax.md). | `ci:minmax-sites` (`node bin/minmax-sites.mjs --changed --check`: runs the module's tests with every `Math.max(`/`Math.min(` in `lib/base.js` recorded, and fails on a site that received a non-integer); `ci:minmax-static` (`node bin/minmax-static.mjs --check`: a routine whose `maxnum`/`minnum` calls in `lib/base.js` are fewer than the reference's floating-point MAX/MIN operations, which catches a site written as a comparison or left as `Math.max` where no test reaches it, has a recorded review in `test/minmax-static.reviewed.json`) |
| X10 | Arrays are indexed directly in the routine, never through a small helper that computes an index from strides (`function hij( r, c ) { return offsetH + ( r - 1 ) * strideH1 + ( c - 1 ) * strideH2; }`, a module-level `get2d( A, s1, s2, o, i, j )`). Count from 1 with a base: `const bH = oH - sH1 - sH2;` then `H[ bH + ( i * sH1 ) + ( j * sH2 ) ]`. `bin/codemod-inline-accessors.mjs` performs the rewrite. | Each such call spends V8's per-function inlining budget, so in hot loops other calls stop being inlined: removing them from twelve modules made `dhseqr` up to 5.4 times as fast, with bit-identical results (ticket 0164). | `lint:no-index-accessor` |
| X11 | A `base.js` function allocates no `Complex128` and no small `Complex128Array` per call. A complex scalar argument is a module-level `{ re, im }` object whose parts are set just before the call that reads it; small complex scratch is a module-level `Complex128Array`, zeroed where it was allocated if the code relies on zeros; a `zdotc`/`zdotu` result comes from `zdotcAssign`/`zdotuAssign`. A `Complex128` that is returned to the caller, or passed to the caller's callback, stays fresh. | These allocations sit in hot loops: removing them made `ztrevc3` 25% faster and `zgees` 14% faster, with bit-identical results (ticket 0170). Reuse is safe because no call re-enters a module while its objects hold a value, and callees only read a `Complex128`'s parts. | `lint:no-per-call-complex-alloc`, `bin/check-complex-scalars.mjs` |

---

## P: Known problems and gates

A gap written only in prose (a PR's deferral list, a doc admitting a check isn't in CI, a
session's summary) has no owner and no check, so it gets dropped. These rules
make an untracked gap fail CI.

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| P1 | Every known problem is a ticket (`tickets/`, `bin/tickets.js`). Anything that admits work is unenforced, failing or deferred cites an open ticket as `ticket NNNN`, and the ticket names it. This covers a CONVENTIONS enforcer marked (warn), (unbuilt), (dup), dead, "not gated" or "not in CI" (the ticket names the rule ID). It covers a line in CONVENTIONS.md, CLAUDE.md, `docs/` or a skill that says "not gated" or "not in CI". And it covers a PR description line that defers work ("not in this PR", "known gaps", "follow-up", "out of scope", ...), with each list item under such a heading. | PRs #19, #20 and #26–#28 deferred about twenty items in prose, and several were dropped. | `ci:tickets` (CONVENTIONS rows, docs and skills, and comments in module code that admit a known problem: TODO/FIXME, "known issue", "not implemented", "differs from the reference", ...); `ci:pr-body` (`bin/tickets.js pr-body`, `.github/workflows/pr-body.yml`) |
| P2 | Every check runs in CI. Each top-level file in `bin/`, each `lint/*.cjs` and each npm script is classified in `bin/checks.json` `scripts` as `gate` (CI runs it), `part` (a module of a gated check), `alias` (a shortcut for gated scripts), `tool` (not a check; `why` required; a name like `check-*`, `verify-*` or `*-smoke` can't be one) or `ticket` (a failing check CI does not run, tracked by an open ticket that names it). A passing check outside CI is not a legal state: gate it. | `bin/bench-smoke.sh` was clean when PR #20 merged and had 90 failures two days later, because CI didn't run it. | `ci:tickets` (`bin/tickets-coverage.js` `checkRegistry`) |
| P3 | Every kind of file in a module (`lib/<pkg>/<r>/...`: `examples/index.js`, `benchmark/*.js`, `docs/repl.txt`, ...) is classified in `bin/checks.json` `artifacts`. It is `gate` (`by` the gated checks that cover it), `ticket` (an open ticket names it) or `unchecked` (`why` required). A new kind of file fails CI until it is classified. | 335 examples and 640 documented signatures went wrong because nothing runs or compares them. | `ci:tickets` (`checkArtifacts`) |
| P4 | Work delegated to an agent or session for a known problem cites its ticket in the brief. Work that ends unfinished updates the ticket with what is left and where it is (branch, worktree, uncommitted files). | A delegated benchmark regeneration left 431 uncommitted files in a worktree and no record anywhere (ticket 0028). | `skill:CLAUDE.md#known-problems` (judgment) |
| P5 | A known problem has one ticket: before opening one, read the open tickets most like it (`tickets.js new` lists them and requires `--reviewed`), and add evidence to the existing ticket when it is the same problem. A defect found while doing other work is fixed in that PR, with its regression test, when it is verified and confined to a module or two; it becomes a ticket only when it is a class across modules, needs a decision, or is too large for the PR. | Duplicates split one problem's evidence (0101 duplicated 0049), and ticketing small verified fixes only grows the queue. | `tickets.js new` (similar open tickets, `--reviewed`) |

## R: Release notes

`CHANGELOG.md` is for people who install the package. Each PR that changes
what they get says so there, in the same PR; a release cuts the accumulated
`## [Unreleased]` entries into a version. Guidance and examples:
`docs/changelog.md`.

| ID | Rule | Rationale | Enforcer |
|---|---|---|---|
| R1 | A PR that changes the published package (module `lib/` code, `lib/*.js`, `index.js`, the published build, consumer-visible `package.json` fields) adds an entry under `## [Unreleased]` in `CHANGELOG.md`, or cuts a release (`node bin/changelog.mjs release X.Y.Z`). When the change is one no user could notice (a comment, JSDoc wording, a bit-identical refactor), its PR description says `Changelog: none — <reason>` instead; the reason is required, printed in the CI log, and judged in review. | Bug fixes such as an off-by-one or a misplaced `return` change results users already have; without an entry written with the fix, nobody can tell them later what changed. | `ci:changelog` (`node bin/changelog.mjs pr`, `.github/workflows/pr-body.yml`); `skill:CLAUDE.md#changelog` (whether an opt-out is honest) |
| R2 | `CHANGELOG.md` starts with `# Changelog`; its first section is `## [Unreleased]`, then `## [X.Y.Z] - YYYY-MM-DD`, newest first. Entries are `- ` items under `### Added`, `Changed`, `Deprecated`, `Removed`, `Fixed`, `Performance`, in that order, each at most once, none empty. A breaking change starts `**Breaking:**`. | One shape, so a reader and the release tool can find things. | `ci:changelog` (`node bin/changelog.mjs lint`) |
| R3 | Entries describe what a user of the package sees: the routine, the arguments for which it was wrong, and what it did. They never describe the project's own tooling: tests, fixtures, the harness, lint, conformance, CI, codemods, tickets, repository paths, `base.js`. | A changelog full of tooling changes hides the fixes that matter to users. | `ci:changelog` (`node bin/changelog.mjs lint`, a word list); `skill:CLAUDE.md#changelog` |

## Appendix A: canonical option strings

Used everywhere: `base.js` dispatch, both validators, tests, examples, and the README (N1, N8).
Fortran letters map to these values. The machine-readable letter → value map is
`spec/options.json` (read by `bin/gen_spec`); `lint/spec-schema.test.cjs` fails if it uses
a value this table doesn't list. Each option parameter's JSDoc type is the literal union of
the values its routine accepts (S14), so `tsc` rejects any other string, and both
validators reject any other string at runtime (V1).

| Param family | Canonical values |
|--------------|------------------|
| `order` | `'row-major'`, `'column-major'` |
| `uplo` | `'upper'`, `'lower'`; `'all'` (lacpy/laset/lacp2, where the reference treats any other letter as the whole matrix) |
| `trans`, `transa`, `transb`, `transr`, `trans_type` | `'no-transpose'`, `'transpose'`, `'conjugate-transpose'`; `transr` (RFP) is `'no-transpose'` and `'transpose'` for `d`, `'no-transpose'` and `'conjugate-transpose'` for `z` |
| `side` | `'left'`, `'right'`; `'both'` (trevc/tgevc/hsein) |
| `diag` | `'unit'`, `'non-unit'` |
| `direct` | `'forward'`, `'backward'` |
| `storev` | `'columnwise'`, `'rowwise'` |
| `norm` | `'max'`, `'one-norm'`, `'inf-norm'`, `'frobenius'` |
| `compz`, `compq` | `'none'`, `'initialize'`, `'update'` |
| `jobz`, `jobvl`, `jobvr`, `jobvs`, `jobvsl`, `jobvsr` | `'no-vectors'`, `'compute-vectors'` |
| `jobu` (gesvd family) | `'all-columns'`, `'economy'`, `'overwrite'`, `'none'` |
| `jobvt` (gesvd family) | `'all-rows'`, `'economy'`, `'overwrite'`, `'none'` |
| `jobu`, `jobv`, `jobq` (ggsvd3/ggsvp3 family) | `'compute-U'`/`'compute-V'`/`'compute-Q'`, `'none'` |
| `jobu`, `jobv`, `jobq` (tgsja family) | `'update'`, `'initialize'`, `'none'` |
| `vect` (orgbr/ormbr/ungbr/unmbr) | `'apply-Q'`, `'apply-P'` |
| `vect` (sbtrd/hbtrd) | `'none'`, `'initialize'`, `'update'` |
| `vect` (gbbrd) | `'no-vectors'`, `'q-only'`, `'p-only'`, `'both'` |
| `range` (eigenvalue selection) | `'all'`, `'value'`, `'index'` |
| `howmny` | `'all'`, `'backtransform'`, `'selected'` |
| `range` (dlarrd, dstebz block selection — not the eigenvalue range) | `'all'`, `'value'`, `'index'` |
| `order` (dlarrd, dstebz — block ordering, NOT the layout `order`) | `'block'`, `'entire'` |
| `fact` (svx family) | `'not-factored'`, `'equilibrate'`, `'factored'` |
| `equed` (gesvx/gbsvx/laqge/laqsy family) | `'none'`, `'row'`, `'column'`, `'both'` |
| `equed` (pbsvx/ppsvx/posvx family) | `'yes'`, `'none'` |
| `sort` | `'none'`, `'sort'` |
| `normin` | `'no'`, `'yes'` |
| `signs` | `'no-signs'`, `'compute-signs'` |
| `way` | `'convert'`, `'revert'` |
| `job` (gebal) | `'none'`, `'permute'`, `'scale'`, `'both'` |
| `job` (hseqr) | `'eigenvalues'`, `'schur'` |
| `job` (ddisna) | `'eigenvalues'`, `'left-vectors'`, `'right-vectors'` |
| `balanc` | `'none'`, `'permute'`, `'scale'`, `'both'` |
| `sense` (geevx/ggevx) | `'none'`, `'eigenvalues'`, `'right-vectors'`, `'both'` |
| `jobv` (gsvj0/gsvj1) | `'compute-v'`, `'apply-v'`, `'no-v'` |
| `eigsrc` (hsein) | `'qr'`, `'no-source'` |
| `initv` (hsein) | `'no-init'`, `'user'` |
| `type` (lascl) | `'general'`, `'lower'`, `'upper'`, `'upper-hessenberg'`, `'lower-band'`, `'upper-band'`, `'band'` |
| `pivot` (lasr) | `'variable'`, `'top'`, `'bottom'` |
| `id` (lasrt) | `'increasing'`, `'decreasing'` |
| `job` (tgsna/trsna) | `'eigenvalues'`, `'eigenvectors'`, `'both'` |
| `job` (trsen) | `'none'`, `'eigenvalues'`, `'subspace'`, `'both'` |
| `bmat` (ARPACK) | `'standard'`, `'generalized'` |
| `which` (ARPACK) | `'LM'`, `'SM'`, `'LA'`, `'SA'`, `'BE'` (ARPACK's own codes) |
| `howmny` (dseupd) | `'all'`, `'partial'`, `'select'` |
| `job` (laic1; an integer in the reference) | `'largest-singular-value'`, `'smallest-singular-value'` |
| `ident` (larfb_gett) | `'identity'`, `'not-identity'` |
| `jobt` (dlarrc) | `'tridiagonal'`, `'ldl'` |
| `cmach` (dlamch) | `'epsilon'`, `'safe-minimum'`, `'precision'`, `'base'`, `'digits'`, `'rounding'`, `'min-exponent'`, `'underflow'`, `'max-exponent'`, `'overflow'` |

## Rulings log (Step 1 conflicts)

These conflicts came up while harvesting the prose. Each was resolved above, and
the prose has been corrected.

| Conflict | Ruling |
|---|---|
| `WORK` as "strided" param with offset `N*strideWORK` (translate skill) | D2/D5/W2: the wrapper form takes no stride; `base.js` uses `strideWork`/`offsetWork` (stride 1 enforced). |
| strided.js signature = base "minus internal workspace" (review guidelines, `fortran-signature` README "elided") | S3/D4: exact equality; workspace is always a param. |
| `<routine>.js` always validates `order` (review/scaffold skills) | D1/V6: only when it takes a non-workspace matrix. |
| `<routine>.js` has "no strides/offsets" (translate skill) | D2/D3: vectors keep strides; only offsets are dropped. |
| strided.js should not validate (the former `CHECKLIST.template.md`) | V1/V3: `strided.js` validates (fail-level gate). |
| Wrapper "commonly" accepts `null` (D5 text) | D5c: **must** (`work-autoalloc` is fail-level). |
| `setReadOnly` vs plain assignment (`module-exports` once accepted both) | F3: `setReadOnly`; `module-exports` and `index-setreadonly` both require it (ticket 0124). |
| `isMatrixTranspose` vs `isTransposeOperation` | V9: `isTransposeOperation`. |
| Apache license header (`ndarray-conformance.md`) | F4: MIT. |
| TODO comments for known issues/uncoverable branches (translate skill) vs `no-todo-base` | J5: no TODO; plain comment, `DIFFERENCES.md`, or a ticket. |
| Pivoting tests: verify residuals, not fixture pivots (translate skill) | T1: match Fortran exactly. The exception is a non-unique, ill-conditioned output, which compares the invariant. **Ratified 2026-11-19.** |
| Use stdlib `is-almost-equal-float64array` in tests (translate skill; 0 modules do) | Dropped. Not a convention; local tolerance helpers stand. |
| CommonJS `require` / "base.js is CommonJS" (translate skill, blis doc) | N4: ESM. |
| index.js native-addon fallback | F3: none. |
| "Only base.js + test.js required initially" | F1: full file set. |
| Quick return in strided.js (open ruling) | V10: in `base.js`; `strided.js` may repeat it, and must before the workspace check. **Ratified 2026-11-19.** |
| Stride-zero policy (open ruling) | V7: reject iff the reference rejects. **Ratified 2026-11-19.** |
| Complex strides in doubles for some routines (`complex-numbers.md`) | C1/C2: always complex elements, doubled internally. |
| Inline complex `abs` "safe to inline" (translate skill) | C3: never; use `cmplx.abs`. |
| `DLAMCH('S') → Number.MIN_VALUE` | X4: smallest normal. |
| strided.js converts IPIV from 1-based | S12: public API is 0-based, passed through. |
| Undersized WORK makes the callee allocate (`dependency-conventions.md`) | W3/D4: it throws. |
| `LWORKL` vs no-LWORK | W1: named exception. |
| Output scalars: own length-1 array, result object, or packed `out` (S10 allowed both; 135 / 66 / 21 routines, 7 mixed) | S10: own length-1 array per scalar, named after the Fortran argument; complex keeps `x, offsetX`. **Ratified 2026-11-19.** |
| EQUED (CHARACTER output) container: returned string (laq*), string in + result object out (gesvx/gbsvx/posvx), single-element Array (pbsvx/ppsvx) | S10: single-element `Array` in/out; laq* return their primary array, svx drivers return INFO with RPVGRW in WORK(1)/RWORK(1) as in the reference. **Ratified 2026-11-19.** |
| Packed matrices in `<routine>.js`: `strideAP` kept, `order` missing in 10 wrappers | D1/D2 apply: `order` first (row-major rejected: packed storage is LAPACK column-major packed), no packed stride. **Ratified 2026-11-19.** |
| Workspace without stride/offset (dgelqt, zgelqt, dpstf2, dpstrf, zpstf2, zpstrf) | S1/D5: `WORK, strideWork, offsetWork`; offset honored, stride must be 1 in `strided.js`. **Ratified 2026-11-19.** |
| ndarray-form result: only `intent: out` arrays (`dgesv` → `{ info, IPIV }`, `dsyev` → `{ info, w }` while `dgeev` returns its eigenvectors) | S15: every array holding a documented result, `out` or `inout`; scratch on exit never; flag-dependent scratch present only when the flags make it a result. The strided and layout forms are unchanged (S1, S10, S11). **Ratified 2026-12-07** (ticket 0154). |
| `zdotc`/`zdotu` return a `Complex128` vs S1's `out, offsetOut` | S1 carve-out: the level-1 BLAS complex dot products return a `Complex128` (as stdlib does); the spec generator omits their `out`. **Ratified 2026-11-19.** |
| `dstebz`/`dlarrd` param `order` vs D1 | D1: D1 governs the layout flag only. **Ratified 2026-11-19.** |
| Drop vs keep `INCX==1` specializations (performance vs optimization policy) | X5. |
| "Aim for L3" vs "no routine ships below L3" | T7: L3 is the definition of done; not yet gated [ticket 0034]. |
| `wrapper-signature` README: an exact wrapper check "would be wrong" | Superseded by S4/`lint:spec-signature`. |
| Bit-identity mandatory (T1, X1) vs. 20 BLAS kernels that reorder sums for speed and document it (ticket 0133) | X8: identity by default; a divergence needs a measured gain, a cost of matching that is more than small, unchanged behavior, a surviving oracle and a written note. Never worse results just to match. **Ratified 2026-12-08.** |
| `run_fortran.sh` can't compile `la_constants` modules (CLAUDE.md, translate skill) | Stale: `test/run_fortran.sh` builds them; list them in `deps_<r>.txt`. |

## Conformance standing

`node lint/verify-corpus.cjs` reports every lint rule over the corpus, and
`bin/spec xcheck` the spec ↔ signature comparison. Both are clean, and the
`spec-*` rules gate CI.
