`dgetrf` computes the LU factorization $PA = LU$ of a general $M \times N$ matrix $A$ by Gaussian elimination with partial pivoting, where $P$ is a permutation, $L$ is unit lower triangular and $U$ is upper triangular.

**Example: the determinant from the factors.** Since $\det P = \pm 1$ and $\det L = 1$, the determinant is the product of the diagonal of $U$, with a sign flip for each row swap:

$$
\det A = (-1)^{s} \prod_i U_{ii}, \qquad s = \text{number of row swaps}.
$$

Take

$$
A = \begin{bmatrix} 0 & 2 & 1 \\ 2 & 1 & 1 \\ 1 & 1 & 0 \end{bmatrix}, \qquad \det A = 3.
$$

Its zero in the top-left corner forces a row swap at the first step.

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgetrf from '@rreusser/blahpack/lapack/dgetrf/ndarray';

const A = array( [
	[ 0, 2, 1 ],
	[ 2, 1, 1 ],
	[ 1, 1, 0 ]
] );

const { info, IPIV } = dgetrf( A );
// info => 0

// At step i, row i was swapped with row IPIV[ i ] (0-based):
ndarray2array( IPIV );
// returns [ 1, 1, 2 ]

// U is the upper triangle; the multipliers of L sit below the diagonal:
ndarray2array( A );
// returns [ [ 2, 1, 1 ], [ 0, 2, 1 ], [ 0.5, 0.25, -0.75 ] ]

let det = 1;
for ( let i = 0; i < 3; i++ ) {
	det *= A.get( i, i );
	if ( IPIV.get( i ) !== i ) {
		det = -det;
	}
}
// det => 3
```

`A` is overwritten by both factors. Its upper triangle, diagonal included, is $U$. Below the diagonal are the entries of $L$, whose unit diagonal is not stored. Here

$$
L = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0.5 & 0.25 & 1 \end{bmatrix}, \qquad
U = \begin{bmatrix} 2 & 1 & 1 \\ 0 & 2 & 1 \\ 0 & 0 & -0.75 \end{bmatrix}.
$$

`IPIV` lists the swaps in order: step 0 swapped rows 0 and 1, and the later steps swapped nothing. One swap makes the sign negative, so $\det A = -(2 \cdot 2 \cdot (-0.75)) = 3$. For a large matrix this product can overflow or underflow; sum $\log |U_{ii}|$ instead. A positive `info` $= i$ means $U_{i-1,i-1}$ is exactly zero, so $A$ is singular and $\det A = 0$.

Reuse the factors to solve $AX = B$ with [`dgetrs`](../dgetrs), to invert $A$ with [`dgetri`](../dgetri), or to estimate its condition number with [`dgecon`](../dgecon). To factor and solve in one call, use [`dgesv`](../dgesv).
