`dgesv` solves a square linear system $AX = B$. It factors $A = PLU$ by Gaussian elimination with partial pivoting, then solves using the factors.

**Example: fit a parabola through three points.** Find $y = c_0 + c_1 x + c_2 x^2$ through $(-1, 4)$, $(1, 0)$ and $(2, 1)$. Each point gives one equation in the unknown coefficients:

$$
\begin{bmatrix} 1 & -1 & 1 \\ 1 & 1 & 1 \\ 1 & 2 & 4 \end{bmatrix}
\begin{bmatrix} c_0 \\ c_1 \\ c_2 \end{bmatrix}
=
\begin{bmatrix} 4 \\ 0 \\ 1 \end{bmatrix}
$$

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgesv from '@rreusser/blahpack/lapack/dgesv/ndarray';

const A = array( [
	[ 1, -1, 1 ],
	[ 1, 1, 1 ],
	[ 1, 2, 4 ]
] );
const B = array( [ [ 4 ], [ 0 ], [ 1 ] ] );

const { info } = dgesv( A, B );
// info => 0

ndarray2array( B );
// returns [ [ 1 ], [ -2 ], [ 1 ] ]
```

The solution overwrites `B`, so the parabola is $y = 1 - 2x + x^2 = (x - 1)^2$. Each column of `B` is a separate right-hand side, and they all share the one factorization. `A` is overwritten by its $L$ and $U$ factors, and the returned `IPIV` records the row swaps. To solve again with the same matrix, pass those factors to [`dgetrs`](../dgetrs) rather than factoring again.

A positive `info` means that $U_{ii}$ is exactly zero, so $A$ is singular. In that case `B` holds no solution. A tiny pivot does not set `info`. To find out how close $A$ is to singular, use [`dgecon`](../dgecon).
