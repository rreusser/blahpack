`dgetri` computes the inverse $A^{-1} = U^{-1} L^{-1} P$ of a general square matrix from its LU factorization $PA = LU$, computed first by [`dgetrf`](../dgetrf).

The example inverts $A = \begin{bmatrix} 2 & 1 \\ 5 & 3 \end{bmatrix}$, whose determinant is $1$, so its inverse $\begin{bmatrix} 3 & -1 \\ -5 & 2 \end{bmatrix}$ has integer entries. The input is built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and the result is read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgetrf from '@rreusser/blahpack/lapack/dgetrf/ndarray';
import dgetri from '@rreusser/blahpack/lapack/dgetri/ndarray';

const A = array( [ [ 2, 1 ], [ 5, 3 ] ] );

const { info, IPIV } = dgetrf( A );
// info => 0

const { info: info2 } = dgetri( A, IPIV );
// info2 => 0

ndarray2array( A );
// returns [ [ 3, -1 ], [ -5, 2 ] ]
```

`A` is overwritten first by the LU factors and then by the inverse; `info = k > 0` means $U_{kk} = 0$ and $A$ is singular. You rarely need the inverse: to solve $Ax = b$, use [`dgetrs`](../dgetrs) with the same factors, or [`dgesv`](../dgesv), which are faster and more accurate.
