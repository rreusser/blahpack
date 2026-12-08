# dgemm: Differences from stdlib-js Reference

Comparison of our translation (`lib/blas/dgemm/`) against the stdlib-js
reference (`@stdlib/blas/base/dgemm`).

---

## [STRUCTURAL] Missing Files

The following files exist in stdlib but are absent from our module:

- `benchmark/` (40 benchmark files covering all layout/transpose combos)
- `docs/types/test.ts` (TypeScript compile-time assertion tests)
- `test/test.dgemm.js` (BLAS-style layout API tests)
- `test/test.ndarray.js` (ndarray API tests in a separate file)
- `test/fixtures/` (100+ individual JSON fixture files per scenario)

Our module has a single `test/test.js` using JSONL fixtures from a shared
`test/fixtures/` directory. Stdlib splits tests into three files and ships
per-scenario JSON fixtures alongside each module.

We also have `LEARNINGS.integrated.md` which does not exist in stdlib.

---

## [OPTIMIZATION] base.js -- 4x4 register-tiled, cache-blocked kernel

The reference (BLAS 3.12.1 `dgemm.f`) uses an axpy form when `op(A) = A`
(NN, NT) and a dot-product form when `op(A) = A**T` (TN, TT). Our `base.js`
keeps those two forms and their per-element order, and runs each as a 4x4
register-tiled kernel with MC x NC x KC (128 x 64 x 256) cache blocking:

- **Axpy form (`op(A) = A`).** Each element of `C` starts as `beta*C` (zero
  when `beta = 0`), then gains `temp*A(i,l)` for `l = 1..K` in turn, with
  `temp = alpha*op(B)(l,j)`, as in the reference. A 4x4 tile of `C` is loaded
  into registers; `temp` for the tile's four columns is computed once per
  K-panel into a fixed 256-term buffer (module scope, not workspace) and
  reused by every row tile, or formed in the tile when the row block has
  fewer than 16 tile rows (where packing would not pay for itself). Between
  K-panels `C` is stored and reloaded, which is exact.
- **Dot form (`op(A) = A**T`).** Each 4x4 tile sums `A(l,i)*op(B)(l,j)` from
  zero over `l = 1..K`, then forms `alpha*temp` (when `beta = 0`) or
  `alpha*temp + beta*C`. Across K-panels the partial sums wait in a fixed
  MC x NC buffer (module scope, not workspace), so the sum is unchanged.
- The transpose is folded into effective row/column strides (`ar`, `ak`,
  `bk`, `bn`), so one code path per form covers both `transb` values and any
  storage layout. Row/column remainders fall to scalar loops in the same
  order. The quick returns and `K = 0` match the reference: with `K = 0` and
  `op(A) = A**T` the reference still forms `alpha*0 (+ beta*C)`, which can
  change the sign of a zero or give NaN for a non-finite `alpha` (ticket
  0158).

- **Verification tier**: bit-identical. Every transpose combination,
  `alpha`/`beta` class (zero, one, general; `K = 0`) and storage layout of
  `A`, `B` and `C` (column-major, row-major, negative and general strides)
  matches gfortran's `dgemm` (`-O2 -ffp-contract=off`) bit for bit, including
  K across panel boundaries, M and N across the MC/NC blocks, and Inf/NaN
  inputs (ticket 0133; `bench/audit-0133/dgemm/conv/check.mjs`). Pinned in CI
  by the `refOrder_*` fixtures in `test/test.strided.js`, run in four layouts
  each; `bench/dgemm-opt/check.mjs` compares the kernel with
  `variants/v0-reference.js` bit for bit.
- **Speed**: parity with the earlier dot-form-only kernel at n = 64 and 512
  (within noise; NN/NT up to ~10% faster at 512), about 15% slower at n = 8
  for NN/NT, where forming `alpha*op(B)` per term costs more than the one
  `alpha` per element of the dot form (`bench/audit-0133/dgemm/conv/`). The
  kernel is still about 4x faster than the reference loop nests.

---

## [SIGNATURE] dgemm.js (Layout Wrapper) -- Missing Validation

**Stdlib** validates:
- `order` (isLayout)
- `transA`, `transB` (isMatrixTranspose)
- `M`, `N`, `K` >= 0
- `LDA >= max(1, nrowsa)` (leading dimension vs actual rows)
- `LDB >= max(1, nrowsb)`
- `LDC >= max(1, valc)`

Uses `@stdlib/math/base/special/fast/max`, `isRowMajor`, `isColumnMajor`
for computing the leading-dimension checks.

**Ours** validates only:
- `order` (isLayout)

Missing: transpose validation, M/N/K range checks, LDA/LDB/LDC dimension
checks. Missing imports: `max`, `isMatrixTranspose`, `isRowMajor`,
`isColumnMajor`.

---

## [SIGNATURE] ndarray.js -- Missing strideC Validation

**Stdlib** validates `strideC1 !== 0` and `strideC2 !== 0` (throws
RangeError for seventeenth/eighteenth arguments).

**Ours** does not validate strideC1 or strideC2.

**Stdlib** also has a bug on line 82: the N-check error message prints `M`
instead of `N` (`Value: \`%d\`.', M`). Our code does the same.

---

## [CONVENTION] ndarray.js -- File Layout

**Stdlib**: JSDoc and eslint directives are inside the file after the
license header, in the standard `// MODULES //` / `// MAIN //` /
`// EXPORTS //` section pattern.

**Ours**: Has a duplicate JSDoc block before the `'use strict'` pragma (one
outside and one inside the standard sections). Also has duplicate imports:
both `isMatrixTranspose` and `isTransposeOperation` are required from the
same module (only `isMatrixTranspose` is used).

---

## [CONVENTION] Parameter Naming

**Stdlib**: Uses `transA`, `transB` (camelCase with uppercase letter).
**Ours**: Uses `transa`, `transb` (all lowercase).

---

## [CONVENTION] index.js -- Native Addon Loading

**Stdlib** uses the `tryRequire` / `isError` pattern to attempt loading
`./native.js` for native BLAS binding fallback:
```js
var tmp = tryRequire( join( __dirname, 'native.js' ) );
if ( isError( tmp ) ) { dgemm = main; } else { dgemm = tmp; }
```

**Ours** simply re-exports `./main.js` without native addon support.

---

## [DOCUMENTATION] index.js -- @module Description

**Stdlib**: Full mathematical description with Unicode operators.
**Ours**: Short description "Double-precision real matrix-matrix multiply."

**Stdlib** examples show expected output values; ours do not.

---

## [DOCUMENTATION] README.md

**Stdlib**: Documents both BLAS-style (`dgemm(order, ...)`) and ndarray
APIs with full parameter lists, notes about early returns, typed-array
view usage, and a complete example section.

**Ours**: Documents only the ndarray API. Has `TODO: Add usage example`
placeholder. Parameter descriptions are less detailed (e.g., "K: number of
superdiagonals" is incorrect for dgemm -- should be "inner dimension" or
"columns of op(A)").

---

## [DOCUMENTATION] docs/repl.txt

**Stdlib**: Documents both the BLAS-style call and the `.ndarray()` method
with full parameter descriptions, return values, notes, and examples.

**Ours**: Documents only the `.ndarray()` method. Parameter descriptions
are minimal (e.g., "specifies the operation type" vs. stdlib's full
description).

---

## [DOCUMENTATION] docs/types/index.d.ts

**Stdlib**: Defines both the BLAS-style call signature (with `Layout`,
`TransposeOperation` types from `@stdlib/types/blas`) and the `ndarray()`
method on the `Routine` interface. Includes `/// <reference types>` and
full JSDoc with examples.

**Ours**: Defines only the ndarray-style signature. Uses bare `string`
types instead of `TransposeOperation`. No license header, no `@stdlib/types`
reference, no JSDoc examples, no BLAS-style call signature.

---

## [TESTING] test/test.js

**Stdlib**: Uses `tape` + `proxyquire` with `IS_BROWSER` skip logic. Tests
are split across `test.js`, `test.dgemm.js`, `test.ndarray.js`. Each test
file loads individual JSON fixtures from `test/fixtures/`.

**Ours**: Uses `node:test` + `node:assert/strict`, with per-case JSON
fixtures in `test/fixtures/` generated from the Fortran reference. Results
are compared exactly (`assertReference` for IEEE bits).

---

## [BENCHMARK] Missing Benchmarks

Stdlib has 40 benchmark files covering every combination of row/column
major, transposed/not-transposed, for both BLAS-style and ndarray APIs.

Ours has no `benchmark/` directory.

---

## [CONVENTION] package.json

| Field | Stdlib | Ours |
|---|---|---|
| `main` | `"./lib"` | `"./lib/index.js"` |
| `directories.benchmark` | Present | Absent |
| `types` | `"./docs/types"` | Absent |
| `scripts` | `{}` | `{"test": "node --test test/test.js"}` |
| `homepage` | Present | Absent |
| `repository` | Present | Absent |
| `bugs` | Present | Absent |
| `engines` | Present | Absent |
| `os` | Present | Absent |
| `keywords` | Present (19 keywords) | Absent |
| `description` | Full math notation | Short description |

---

## [CONVENTION] examples/index.js

**Stdlib**: Uses `@stdlib/random/array/discrete-uniform` to generate random
data, calls both BLAS-style and ndarray APIs, prints output.

**Ours**: Hard-coded small example, calls only `base.js` directly (not
through the public API), no BLAS-style call.
