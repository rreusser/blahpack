<div align="center">
  <img width="377px" src="./blahpack.png" alt="BLAHPACK">
</div>

# BLAHPACK

Idiomatic JavaScript implementations of BLAS and LAPACK routines (hence the portmanteau "BLA"), translated from the Fortran reference implementations via an LLM (hence the resulting "BLAH").

***WARNING:*** *this library is **experimental**. It has yielded very good results in all cases I've tried. I have encountered minor bugs and inconsistencies and am working to increase test coverage and validate rigorously against the reference Fortran implementations. You have been warned. You should consider this useful but validate your work.*

## Install

```bash
npm install @rreusser/blahpack
```

The package is ES modules only and ships TypeScript declarations. The code it needs from [stdlib](https://github.com/stdlib-js/stdlib) is bundled in, so its only dependency is `@stdlib/types`, which holds nothing but those declarations' types. Import each routine from its own subpath, `@rreusser/blahpack/<blas|lapack|arpack>/<routine>`, so you load only that routine and what it calls. Every routine is also a named export of the package root (`import { dgesv } from '@rreusser/blahpack'`).

## Usage

Each routine has the reference routine's arguments and comes in up to three forms.

**The layout form** (the default export) takes a storage order and leading dimensions, as LAPACKE does. Arrays are typed arrays: `Float64Array` for real data and stdlib's [`Complex128Array`](https://github.com/stdlib-js/array-complex128) for complex data.

```js
import dgesv from '@rreusser/blahpack/lapack/dgesv';

// Solve A X = B, with A 3×3 (stored column-major) and one right-hand side.
const A = new Float64Array( [ 4, 1, 2, 1, 3, 0, 2, 0, 5 ] );
const B = new Float64Array( [ 1, 2, 3 ] );
const IPIV = new Int32Array( 3 );

const info = dgesv( 'column-major', 3, 1, A, 3, IPIV, 1, B, 3 );
// info: 0
// B:    [ ~-0.3023, ~0.7674, ~0.7209 ]  (the solution X)
// A:    its LU factors; IPIV: the pivot indices, 0-based
```

**The strided form**, `.strided`, takes each array's strides and offset instead: views into a larger buffer, row-major data, or any other layout, with no copying.

```js
// The same system, stored row-major from index 1 of a larger buffer.
const A2 = new Float64Array( [ 0, 4, 1, 2, 1, 3, 0, 2, 0, 5 ] );
const B2 = new Float64Array( [ 1, 2, 3 ] );

dgesv.strided( 3, 1, A2, 3, 1, 1, new Int32Array( 3 ), 1, 0, B2, 1, 1, 0 );
// B2: [ ~-0.3023, ~0.7674, ~0.7209 ]
```

**The ndarray form**, at `<routine>/ndarray`, takes [stdlib ndarrays](https://github.com/stdlib-js/ndarray), or any object with `dtype`, `data`, `shape`, `strides` and `offset`. Dimensions come from the shapes, outputs are allocated (or passed in a final `out` object), and the result is returned as an object. Most routines whose arrays are full matrices and vectors have one (562 of them); banded, packed and RFP routines have only the first two forms.

```js
import array from '@stdlib/ndarray-array';
import dgesv from '@rreusser/blahpack/lapack/dgesv/ndarray';

const A = array( [ [ 4, 1, 2 ], [ 1, 3, 0 ], [ 2, 0, 5 ] ] );
const B = array( [ [ 1 ], [ 2 ], [ 3 ] ] );

const { info, IPIV } = dgesv( A, B );
// info: 0; B now holds X; IPIV is a new int32 ndarray
```

A few conventions hold across all of them:

- Option arguments are strings: `'column-major'`, `'no-transpose'`, `'upper'`, `'compute-vectors'`, and so on. Each routine's page lists the ones it takes.
- Index arrays (pivots, permutations) are 0-based.
- A routine that returns LAPACK's `INFO` returns it: 0 on success, or a positive status such as the index of a zero pivot. Invalid arguments throw a `TypeError` or `RangeError` instead.
- Workspace arguments (`WORK`, `IWORK`, …) can be `null` in the layout form, which then allocates them. The ndarray form always allocates its own.
- Complex strides and offsets count complex elements, not real numbers.

```js
import dsyev from '@rreusser/blahpack/lapack/dsyev';

const S = new Float64Array( [ 2, 1, 0, 1, 2, 1, 0, 1, 2 ] );
const w = new Float64Array( 3 );
dsyev( 'column-major', 'compute-vectors', 'upper', 3, S, 3, w, 1, null );
// w: [ ~0.5858, 2, ~3.4142 ]; S: the eigenvectors
```

### In the browser

Each routine is also built as a standalone ES module, so a page can load one routine straight from a CDN with no build step:

```html
<script type="module">
import dgesv from 'https://cdn.jsdelivr.net/npm/@rreusser/blahpack@0.1.0/dist/lapack/dgesv.js';
</script>
```

In an [Observable](https://observablehq.com) notebook, import it as an npm module:

```js
import dgesv from "npm:@rreusser/blahpack/lapack/dgesv";
```

## What's included

### Linear systems

| Problem | Real | Complex |
|---|---|---|
| General solve (LU) | [`dgesv`](lib/lapack/dgesv) | [`zgesv`](lib/lapack/zgesv) |
| Triangular solve | [`dtrsm`](lib/blas/dtrsm), [`dtrtrs`](lib/lapack/dtrtrs) | [`ztrsm`](lib/blas/ztrsm) |
| SPD / Hermitian PD solve (Cholesky) | [`dposv`](lib/lapack/dposv) | [`zposv`](lib/lapack/zposv) |
| Least-squares (QR / LQ) | [`dgels`](lib/lapack/dgels) | |

### Factorizations

| Factorization | Real | Complex |
|---|---|---|
| LU (partial pivoting) | [`dgetrf`](lib/lapack/dgetrf) | [`zgetrf`](lib/lapack/zgetrf) |
| Cholesky | [`dpotrf`](lib/lapack/dpotrf) | [`zpotrf`](lib/lapack/zpotrf) |
| QR | [`dgeqrf`](lib/lapack/dgeqrf) | [`zgeqrf`](lib/lapack/zgeqrf) |
| LQ | [`dgelqf`](lib/lapack/dgelqf) | [`zgelqf`](lib/lapack/zgelqf) |
| QR with column pivoting | | [`zgeqp3`](lib/lapack/zgeqp3) |
| Bidiagonal reduction | [`dgebrd`](lib/lapack/dgebrd) | [`zgebrd`](lib/lapack/zgebrd) |
| Hessenberg reduction | | [`zgghrd`](lib/lapack/zgghrd) |

### Eigenvalues and singular values

| Problem | Real | Complex |
|---|---|---|
| SVD | [`dgesvd`](lib/lapack/dgesvd) | [`zgesvd`](lib/lapack/zgesvd) |
| Symmetric / Hermitian eigenvalues | [`dsyev`](lib/lapack/dsyev) | |
| Generalized eigenvalues | | [`zggev`](lib/lapack/zggev) |
| Bidiagonal SVD | [`dbdsqr`](lib/lapack/dbdsqr) | [`zbdsqr`](lib/lapack/zbdsqr) |
| Symmetric tridiagonal eigenvalues | [`dsterf`](lib/lapack/dsterf), [`dsteqr`](lib/lapack/dsteqr) | [`zsteqr`](lib/lapack/zsteqr) |
| Generalized Schur / QZ | | [`zhgeqz`](lib/lapack/zhgeqz) |

### Matrix inverse

| Problem | Real | Complex |
|---|---|---|
| General inverse (from LU) | [`dgetri`](lib/lapack/dgetri) | [`zgetri`](lib/lapack/zgetri) |
| Triangular inverse | [`dtrtri`](lib/lapack/dtrtri) | [`ztrtri`](lib/lapack/ztrtri) |
| SPD / Hermitian PD inverse (from Cholesky) | [`dpotri`](lib/lapack/dpotri) | |

### Orthogonal / unitary transforms

| Operation | Real | Complex |
|---|---|---|
| Apply Q from QR | [`dormqr`](lib/lapack/dormqr) | [`zunmqr`](lib/lapack/zunmqr) |
| Apply Q from LQ | [`dormlq`](lib/lapack/dormlq) | [`zunmlq`](lib/lapack/zunmlq) |
| Apply Q from bidiag | [`dormbr`](lib/lapack/dormbr) | [`zunmbr`](lib/lapack/zunmbr) |
| Generate Q from QR | [`dorgqr`](lib/lapack/dorgqr) | [`zungqr`](lib/lapack/zungqr) |
| Generate Q from LQ | [`dorglq`](lib/lapack/dorglq) | [`zunglq`](lib/lapack/zunglq) |
| Generate Q from bidiag | [`dorgbr`](lib/lapack/dorgbr) | [`zungbr`](lib/lapack/zungbr) |
| Generate Q from tridiag | [`dorgtr`](lib/lapack/dorgtr) | |

### BLAS (building blocks)

**Real (double):**
[`daxpy`](lib/blas/daxpy),
[`dcopy`](lib/blas/dcopy),
[`ddot`](lib/blas/ddot),
[`dgemm`](lib/blas/dgemm),
[`dgemv`](lib/blas/dgemv),
[`dger`](lib/blas/dger),
[`dnrm2`](lib/blas/dnrm2),
[`drot`](lib/blas/drot),
[`dscal`](lib/blas/dscal),
[`dswap`](lib/blas/dswap),
[`dsymv`](lib/blas/dsymv),
[`dsyr`](lib/blas/dsyr),
[`dsyr2`](lib/blas/dsyr2),
[`dsyr2k`](lib/blas/dsyr2k),
[`dsyrk`](lib/blas/dsyrk),
[`dtrmm`](lib/blas/dtrmm),
[`dtrmv`](lib/blas/dtrmv),
[`dtrsm`](lib/blas/dtrsm),
[`idamax`](lib/blas/idamax)

**Complex (double-complex):**
[`dcabs1`](lib/blas/dcabs1),
[`dznrm2`](lib/blas/dznrm2),
[`izamax`](lib/blas/izamax),
[`zaxpy`](lib/blas/zaxpy),
[`zcopy`](lib/blas/zcopy),
[`zdotc`](lib/blas/zdotc),
[`zdrot`](lib/blas/zdrot),
[`zdscal`](lib/blas/zdscal),
[`zgemm`](lib/blas/zgemm),
[`zgemv`](lib/blas/zgemv),
[`zgerc`](lib/blas/zgerc),
[`zhemv`](lib/blas/zhemv),
[`zher2`](lib/blas/zher2),
[`zher2k`](lib/blas/zher2k),
[`zherk`](lib/blas/zherk),
[`zscal`](lib/blas/zscal),
[`zswap`](lib/blas/zswap),
[`ztrmm`](lib/blas/ztrmm),
[`ztrmv`](lib/blas/ztrmv),
[`ztrsm`](lib/blas/ztrsm)

## License

&copy; 2026 Ricky Reusser. MIT License.
