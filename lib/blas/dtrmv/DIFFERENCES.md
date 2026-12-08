# dtrmv: Differences from stdlib-js Reference

Comparison of our translation (`lib/blas/dtrmv/`) against the stdlib-js
reference (`@stdlib/blas/base/dtrmv`).

---

## [STRUCTURAL] Missing Files

- `benchmark/benchmark.js`, `benchmark/benchmark.ndarray.js`
- `docs/types/test.ts`
- `test/test.dtrmv.js` (BLAS-style tests)
- `test/test.ndarray.js`
- `test/fixtures/` (34 individual JSON fixture files)

Our module has `LEARNINGS.integrated.md` (not in stdlib).

---

## [SIGNATURE] base.js -- Matching Signatures

Both have the same base.js signature:
```
dtrmv( uplo, trans, diag, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX )
```

**Stdlib** uses `@stdlib/ndarray/base/assert/is-row-major` to detect layout
and swap loop dimensions. Variable naming uses `sa0`/`sa1` (dimension 0/1)
convention and `nonunit` boolean.

**Ours** uses similar structure with `sa1`/`sa2`, `nounit` boolean. The
variable naming differs (`nonunit` vs `nounit`) but logic is equivalent.

---

## [SIGNATURE] dtrmv.js (Layout Wrapper) -- Missing Validation

Both have the same signature:
```
dtrmv( order, uplo, trans, diag, N, A, LDA, x, strideX )
```

**Stdlib** validates: order, uplo, trans, diag, N >= 0, LDA >= max(1, N),
strideX != 0.

**Ours** validates only: order (isLayout). Missing: uplo, trans, diag, N,
LDA, strideX.

---

## [SIGNATURE] ndarray.js -- Missing Stride Validation

Both have the same signature:
```
dtrmv( uplo, trans, diag, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX )
```

**Stdlib** validates: uplo, trans, diag, N >= 0, strideA1 != 0,
strideA2 != 0, strideX != 0.

**Ours** validates: uplo, trans, diag, N >= 0, strideX != 0.
Missing: strideA1 != 0, strideA2 != 0.

Uses import names: `isMatrixTriangle`, `isTransposeOperation`, `isDiagonal`
in stdlib vs `isMatrixTriangle`, `isDiagonalType` + duplicate
`isMatrixTranspose`/`isTransposeOperation` in ours.

---

## [CONVENTION] ndarray.js -- Duplicate Imports

**Ours** imports the transpose-operation checker twice under different names:
```js
var isMatrixTranspose = require( '@stdlib/blas/base/assert/is-transpose-operation' );
...
var isTransposeOperation = require( '@stdlib/blas/base/assert/is-transpose-operation' );
```
This is dead code duplication.

**Stdlib** imports it once as `isTransposeOperation`.

Also, our diagonal type checker is named `isDiagonalType` while stdlib
names it `isDiagonal`.

---

## [CONVENTION] ndarray.js -- Duplicate JSDoc

**Ours** has a JSDoc block above the `'use strict'` pragma and another
inside the `// MAIN //` section. **Stdlib** has only the inner block.

---

## [CONVENTION] index.js -- Native Addon Loading

**Stdlib** uses `tryRequire`/`isError` pattern.
**Ours** re-exports `./main.js` directly.

---

## [DOCUMENTATION] index.js -- Examples

**Stdlib**: BLAS-style example with expected output values in comments.
**Ours**: Both BLAS-style and ndarray examples, no expected output.

---

## [DOCUMENTATION] README.md

**Stdlib**: Both APIs documented.
**Ours**: Ndarray API only.

---

## [DOCUMENTATION] docs/types/index.d.ts

**Stdlib**: Both BLAS-style (with `Layout`, `MatrixTriangle`,
`TransposeOperation`, `DiagonalType` types) and `ndarray()` signatures.
Full JSDoc with examples.

**Ours**: Only ndarray-style. Bare `string` types. No license, no examples.

---

## [TESTING] test/test.js

**Stdlib**: `tape`, split into 3 test files, 34 JSON fixture files.
**Ours**: `node:test`, single file, JSONL fixtures.

---

## [BENCHMARK] Missing Benchmarks

Stdlib has 2 JS benchmark files. Ours has none.

---

## [CONVENTION] package.json

| Field | Stdlib | Ours |
|---|---|---|
| `main` | `"./lib"` | `"./lib/index.js"` |
| `directories.benchmark` | Present | Absent |
| `types` | `"./docs/types"` | Absent |
| `scripts` | `{}` | `{"test": "node --test test/test.js"}` |
| `homepage`, `repository`, `bugs` | Present | Absent |
| `engines`, `os`, `keywords` | Present | Absent |
| `description` | Unicode (`x = A*x` or `x = A^T*x`) | ASCII (`x := A*x` or `x := A**T*x`) |

---

## [OPTIMIZATION] base.js -- Layout-adaptive four-wide blocked kernel

The reference (BLAS 3.12.1 `dtrmv.f`) walks one column (or row) of the
triangle at a time. Our `base.js` folds the transpose into logical strides
(`B = op(A)`, which also flips which triangle `B` occupies, collapsing the
four `(uplo, trans)` cases into two) and then selects whichever of two
four-wide blocked forms walks `B`'s smaller-stride dimension in the inner
loop: **dot form** (four rows per pass, four accumulators) or **axpy form**
(four columns per pass, one fused update of `x`). Per block the 4x4
triangular diagonal corner is scalar code; the rest is a dense four-wide
loop. Rows are processed toward the triangle's empty side and columns away
from it, so every `x` entry is read before it is overwritten -- the same
in-place dataflow as the reference. `diag = 'unit'` never reads the diagonal.

- **Order of summation**: each output is one chain, from the diagonal
  product outward, in the reference's order: `B` upper adds columns
  `j > i` ascending, `B` lower adds `j < i` descending. The axpy form adds
  its four columns to `x[i]` one at a time; the dot form's lower rectangle
  walks `j` downward. Neither costs measurable time (ticket 0133,
  `bench/audit-0133/dtrmv.md`).
- **Verification tier**: bit-identical. 0 of 18432 cases differ from
  gfortran `DTRMV` (`-O2 -ffp-contract=off`) over all 8
  `uplo x trans x diag` branches, `N` in 0..33, 64, 129, four `A` layouts,
  `strideX` in {1, 2, -1, -3} and mixed-magnitude, near-cancelling and
  zero-laden data (`bench/audit-0133/dtrmv/check.mjs`). Pinned in CI by the
  Fortran `refOrder_*` cases in `test/test.strided.js` (four `A` layouts,
  `strideX` in {1, -1, 2, -3}) and gated bit for bit against the preserved
  reference kernel (`bench/dtrmv-opt/check.mjs`).
- **Measured**: 2.0-2.1x col-major and 2.4x row-major at `n` in {500, 2000},
  all `uplo x trans` combos (`bench/dtrmv-opt/bench.mjs`).
- **Oracle preserved**: `bench/dtrmv-opt/variants/v0-reference.js`.

## [SEMANTICS] base.js -- Zero entries of x skip their columns (ticket 0156)

Without a transpose the reference skips column `j` (`IF (X(J).NE.ZERO)`):
no product with the diagonal, no update with the column. So an Inf or NaN
in a column that a zero of `x` selects never reaches the result, and a `-0`
in `x` is never multiplied by the diagonal. The kernel keeps those results:

- **axpy form**: a block of four columns holding a zero of `x` is done one
  column at a time in reference order, with the skip; the other blocks are
  fused as before. The leftover columns skip as the reference does, and only
  without a transpose (the reference's transposed branches never skip, so a
  zero there meets an Inf in `A` and gives NaN, as in the reference).
- **dot form**: a row sum cannot leave a column out, but leaving out `0*a`
  changes the sum only when `a` is Inf or NaN (the sum is then NaN) or when
  the sum is zero (its sign). A block whose four sums have a zero or NaN
  product stops the blocked loop, and the remaining rows are done one at a
  time in reference order with the skips.

Finite data without zeros in `x` takes the same path as before. Verified bit
for bit (signed zeros included, any NaN equal) against the Fortran `zs_*`
cases in `test/test.strided.js` over four `A` layouts and both signs of
`strideX`, transposed calls included.
