`dsyrk` computes the symmetric rank-$k$ update $C \leftarrow \alpha A A^\mathsf{T} + \beta C$, or $C \leftarrow \alpha A^\mathsf{T} A + \beta C$ with `trans = 'transpose'`, writing only one triangle of $C$.

**Example: the normal-equations matrix of a line fit.** Fitting $y = c_0 + c_1 x$ at $x = 0, 1, 2$ gives the design matrix $A = \begin{bmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{bmatrix}$, and the normal equations $A^\mathsf{T}A\,c = A^\mathsf{T}b$ need its Gram matrix $A^\mathsf{T}A = \begin{bmatrix} 3 & 3 \\ 3 & 5 \end{bmatrix}$. The input is built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and the result is read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dsyrk from '@rreusser/blahpack/blas/dsyrk/ndarray';

const A = array( [ [ 1, 0 ], [ 1, 1 ], [ 1, 2 ] ] );
const C = array( [ [ 0, 0 ], [ 0, 0 ] ] );

dsyrk( 'upper', 'transpose', 1.0, A, 0.0, C );
ndarray2array( C );
// returns [ [ 3, 3 ], [ 0, 5 ] ]
```

Only the upper triangle of `C` is written; the entry below the diagonal is left as it was, since the matrix is symmetric. That triangle is what [`dpotrf`](../../lapack/dpotrf) and [`dposv`](../../lapack/dposv) read with `uplo = 'upper'`. To solve a least-squares problem without forming $A^\mathsf{T}A$, which squares its condition number, use [`dgels`](../../lapack/dgels).
