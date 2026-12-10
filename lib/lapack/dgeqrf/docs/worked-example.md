`dgeqrf` computes a QR factorization $A = QR$ of a real $M \times N$ matrix: $Q$ is orthogonal and $R$ is upper triangular.

**Example: an orthonormal basis for two vectors.** The columns of

$$
A = \begin{bmatrix} 1 & 3 \\ 1 & 1 \\ 1 & 1 \\ 1 & 3 \end{bmatrix}
$$

span a plane in $\mathbb{R}^4$. Gram–Schmidt gives an orthonormal basis for it. The first column has length 2, so $q_1 = \tfrac{1}{2}(1, 1, 1, 1)$. The second column has $a_2 \cdot q_1 = 4$, and $a_2 - 4q_1 = (1, -1, -1, 1)$ has length 2, so $q_2 = \tfrac{1}{2}(1, -1, -1, 1)$. Then $A = QR$ with

$$
R = \begin{bmatrix} 2 & 4 \\ 0 & 2 \end{bmatrix}.
$$

`dgeqrf` reaches the same factorization with Householder reflections, which keep $Q$ orthogonal to working precision even when the columns are nearly parallel.

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgeqrf from '@rreusser/blahpack/lapack/dgeqrf/ndarray';
import dorgqr from '@rreusser/blahpack/lapack/dorgqr/ndarray';

const A = array( [
	[ 1, 3 ],
	[ 1, 1 ],
	[ 1, 1 ],
	[ 1, 3 ]
] );

const { info, TAU } = dgeqrf( A );
// info => 0

// R sits in the upper triangle of `A`:
const R = [ [ A.get( 0, 0 ), A.get( 0, 1 ) ], [ 0, A.get( 1, 1 ) ] ];
// R => [ [ -2, -4 ], [ 0, 2 ] ]

// The Householder vectors sit below the diagonal, with their scalars in `TAU`:
ndarray2array( A );
// returns [ [ -2, -4 ], [ ~0.33333, 2 ], [ ~0.33333, 0.4 ], [ ~0.33333, -0.2 ] ]
ndarray2array( TAU );
// returns [ 1.5, ~1.66667 ]

// Form the 4×2 matrix Q explicitly; it overwrites `A`:
const { info: info2 } = dorgqr( A, TAU );
// info2 => 0
ndarray2array( A );
// returns [ [ -0.5, 0.5 ], [ -0.5, -0.5 ], [ -0.5, -0.5 ], [ -0.5, 0.5 ] ]
```

On exit, `A` holds $R$ on and above the diagonal. $Q$ is not formed: it is stored as a product of $\min(M, N)$ reflectors $H_k = I - \tau_k v_k v_k^\mathsf{T}$, where $v_k$ has a 1 in position $k$ (not stored) and the entries below the diagonal of column $k$ after it. Here $v_1 = (1, \tfrac13, \tfrac13, \tfrac13)$ and $\tau_1 = 1.5$. LAPACK does not make the diagonal of $R$ positive: the first entry came out $-2$, so $q_1$ came out as $-\tfrac12(1, 1, 1, 1)$. Flipping the sign of a column of $Q$ and the matching row of $R$ gives the same product. The returned `info` is always 0.

To form $Q$, call [`dorgqr`](../dorgqr) as above; to multiply by $Q$ or $Q^\mathsf{T}$ without forming it, use [`dormqr`](../dormqr). To solve a least-squares problem in one call, use [`dgels`](../dgels); for a rank-revealing factorization with column pivoting, use [`dgeqp3`](../dgeqp3).
