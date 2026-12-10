`dpotri` computes the inverse $A^{-1} = (LL^\mathsf{T})^{-1}$ of a symmetric positive definite matrix from its Cholesky factor, computed first by [`dpotrf`](../dpotrf).

The example inverts $A = \begin{bmatrix} 4 & 2 \\ 2 & 2 \end{bmatrix}$, whose inverse is $\begin{bmatrix} 0.5 & -0.5 \\ -0.5 & 1 \end{bmatrix}$. The input is built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and the result is read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dpotrf from '@rreusser/blahpack/lapack/dpotrf/ndarray';
import dpotri from '@rreusser/blahpack/lapack/dpotri/ndarray';

const A = array( [ [ 4, 2 ], [ 2, 2 ] ] );

const { info } = dpotrf( 'lower', A );
// info => 0

const { info: info2 } = dpotri( 'lower', A );
// info2 => 0

// The inverse fills the lower triangle; the upper triangle still holds A:
ndarray2array( A );
// returns [ [ 0.5, 2 ], [ -0.5, 1 ] ]
```

Only the triangle named by `uplo` holds the inverse, which is symmetric; mirror it if you need the full matrix. You rarely need the inverse: to solve $Ax = b$, use [`dpotrs`](../dpotrs) with the same factor, or [`dposv`](../dposv), which are faster and more accurate. A natural use is the covariance $(A^\mathsf{T}A)^{-1}$ of least-squares estimates.
