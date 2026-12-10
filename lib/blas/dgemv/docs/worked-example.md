`dgemv` computes $y \leftarrow \alpha A x + \beta y$, or $y \leftarrow \alpha A^\mathsf{T} x + \beta y$ with `'transpose'`. With $\alpha = -1$, $\beta = 1$ and $y = b$ it forms the residual $r = b - Ax$ of a candidate solution $x$ of $Ax = b$ in one call, the quantity that iterative refinement and convergence tests are built on.

The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads the result with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgemv from '@rreusser/blahpack/blas/dgemv/ndarray';

const A = array( [
	[ 2, 1 ],
	[ 1, 3 ]
] );
const x = array( [ 1, 2 ] ); // a guess at the solution of A x = b
const r = array( [ 5, 6 ] ); // starts as b, ends as b - A x

dgemv( 'no-transpose', -1.0, A, x, 1.0, r );
ndarray2array( r );
// returns [ 1, -1 ]
```

Here $Ax = (4, 7)$, so the guess misses by $r = (1, -1)$. `y` is overwritten (and returned); `A` and `x` are unchanged. For many right-hand sides at once, use [`dgemm`](../dgemm); [`dgerfs`](../../lapack/dgerfs) uses this residual to refine an LU solution.
