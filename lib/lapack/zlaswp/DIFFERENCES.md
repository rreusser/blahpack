# zlaswp: Differences from stdlib-js Reference

Compared against: `@stdlib/lapack/base/zlaswp`

## [STRUCTURAL] Missing Files

- **Missing** `README.md` -- stdlib has full README; ours has no README.md at all
- **Missing** `benchmark/benchmark.js` -- stdlib has JS benchmarks
- **Missing** `benchmark/benchmark.ndarray.js` -- stdlib has ndarray benchmarks
- **Missing** `docs/types/test.ts` -- stdlib has TypeScript tests
- **Missing** `test/test.zlaswp.js` -- stdlib has separate test for layout wrapper
- **Missing** `test/test.ndarray.js` -- stdlib has separate test for ndarray API
- **Missing** `test/fixtures/` -- stdlib has 24 JSON fixture files (row_major/column_major variants with stride, offset, and reverse pivot configurations)
- **Extra** `LEARNINGS.integrated.md` -- not present in stdlib (note: ours also lacks it, unlike other modules)

## [SIGNATURE] Critical API Differences

`zlaswp` and `dlaswp` take the same arguments in the same order with the same meaning, at every level (ticket 0038).

### `zlaswp.js` (layout wrapper)
- **Ours**: `zlaswp( order, N, A, LDA, k1, k2, inck, IPIV, strideIPIV )` -- 9 params; the strided projection of the ndarray signature
- **Stdlib**: `zlaswp( order, N, A, LDA, k1, k2, IPIV, incx )` -- 8 params
- Stdlib's single `incx` both selects direction (sign) and strides `IPIV`. Ours splits it: `inck` selects direction, `strideIPIV` strides `IPIV` (offset from `stride2offset( k2+1, strideIPIV )`; the pivot for row `k` is at `IPIV[ o + k*strideIPIV ]`, matching ndarray). Stdlib `incx = ±1` ≡ ours `inck = ±1, strideIPIV = 1`. Stdlib `incx = 0` is a no-op; ours `inck = 0` applies pivots in order (as ndarray does). For `|incx| > 1`, stdlib reads row `k`'s pivot at `IPIV[ k1 + (k-k1)*|incx| ]` (Fortran convention); ours at `IPIV[ k*strideIPIV ]`.
- **Stdlib** has `@example` blocks in JSDoc; ours does not

### `strided.js` (stdlib's `ndarray.js`)
- Same signature as stdlib: `zlaswp( N, A, strideA1, strideA2, offsetA, k1, k2, inck, IPIV, strideIPIV, offsetIPIV )`, with `k1 <= k2`, the pivot for row `k` at `IPIV[ offsetIPIV + k*strideIPIV ]`, and `inck < 0` applying the pivots from `k2` down to `k1`
- **Ours**: has validation (throws `RangeError` for `N < 0`)
- **Stdlib**: no validation in ndarray

### `base.js`
- Same signature as stdlib's: `zlaswp( N, A, strideA1, strideA2, offsetA, k1, k2, inck, IPIV, strideIPIV, offsetIPIV )`, a raw loop from `k1` in steps of `inck`, reading `IPIV` from `offsetIPIV` in steps of `strideIPIV`
- **Stdlib** delegates row-major swaps to `dswap`; ours tiles columns in blocks of 32 for both layouts

## [CONVENTION] Coding Style

- **Ours**: has `/* eslint-disable max-len, max-params */`
- **Ours**: uses `stride2offset` in layout wrapper
- **Stdlib**: computes strides/offsets inline using layout-aware logic
- **Ours**: description "Performs a series of row interchanges on a complex double-precision matrix `A`"
- **Stdlib**: description "Performs a series of row interchanges on a matrix `A` using pivot indices stored in `IPIV`"
- **Ours**: `@param {integer} inck - direction in which to apply pivots` / `@param {integer} strideIPIV - IPIV stride length`
- **Stdlib**: `@param {Int32Array} IPIV - vector of pivot indices` / `@param {integer} incx - increment between successive values of IPIV`

## [CONVENTION] index.js

- **Ours**: directly exports `main`; no native addon loading pattern
- **Stdlib**: has `tryRequire('./native.js')` pattern
- **Ours**: example `zlaswp( 'row-major', N, A, N, 0, 2, 1, IPIV, 1 )` -- 9 args
- **Stdlib**: example `zlaswp( 'row-major', 2, A, 2, 0, 2, IPIV, 1 )` -- 8 args with result
- **Ours**: strided example `zlaswp.strided( N, A, N, 1, 0, 0, 2, -1, IPIV, 1, 0 )` -- inck before IPIV, as in stdlib
- **Stdlib**: ndarray example `zlaswp.ndarray( 2, A, 2, 1, 0, 0, 2, 1, IPIV, 1, 0 )`

## [CONVENTION] main.js

- Identical (no differences)

## [DOCUMENTATION] JSDoc / README

- README: **ours has no README.md at all** -- this is the only overlapping module completely missing its README
- repl.txt differences substantial (160 diff lines)
- TypeScript type differences (136 diff lines)

## [DOCUMENTATION] package.json

- **Ours**: `"description": "Performs a series of row interchanges (complex double-precision)."`
- **Stdlib**: `"description": "Perform a series of row interchanges on an input matrix."`
- **Ours**: `"main": "./lib/index.js"`; **Stdlib**: `"main": "./lib"`
- Standard missing fields: types, homepage, repository, bugs, engines, os, benchmark dir

## [TESTING] Test Structure

- **Ours**: single `test/test.js`
- **Stdlib**: three test files plus 24 fixture JSONs

## [BENCHMARK] Missing Benchmarks

- **Ours**: no benchmark directory
- **Stdlib**: has `benchmark/benchmark.js` and `benchmark/benchmark.ndarray.js`

## [CONVENTION] examples/index.js

- Significant differences (46 diff lines)
