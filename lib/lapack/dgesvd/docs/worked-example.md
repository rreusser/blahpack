`dgesvd` computes the singular value decomposition $A = U \Sigma V^\mathsf{T}$ of a real $M \times N$ matrix. $U$ and $V$ are orthogonal, and $\Sigma$ is diagonal with the singular values $\sigma_1 \ge \sigma_2 \ge \dots \ge 0$.

**Example: the best rank-1 approximation.** Take

$$
A = \begin{bmatrix} 3 & 2 & 2 \\ 2 & 3 & -2 \end{bmatrix}.
$$

Here $AA^\mathsf{T} = \begin{bmatrix} 17 & 8 \\ 8 & 17 \end{bmatrix}$, with eigenvalues $25$ and $9$, so the singular values are $\sigma_1 = 5$ and $\sigma_2 = 3$. The leading singular vectors are $u_1 = \tfrac{1}{\sqrt2}(1, 1)$ and $v_1 = \tfrac{1}{\sqrt2}(1, 1, 0)$. By the Eckart–Young theorem, the closest rank-1 matrix to $A$ is $\sigma_1 u_1 v_1^\mathsf{T}$, and its error, measured in the 2-norm, is $\sigma_2 = 3$.

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgesvd from '@rreusser/blahpack/lapack/dgesvd/ndarray';

const A = array( [
	[ 3, 2, 2 ],
	[ 2, 3, -2 ]
] );

const { info, s, U, VT } = dgesvd( 'economy', 'economy', A );
// info => 0

// The singular values, in descending order:
ndarray2array( s );
// returns [ 5, 3 ]

// The first column of `U` and the first row of `VT`:
const u1 = [ U.get( 0, 0 ), U.get( 1, 0 ) ];
// u1 => [ ~-0.70711, ~-0.70711 ]
const v1 = [ VT.get( 0, 0 ), VT.get( 0, 1 ), VT.get( 0, 2 ) ];
// v1 => [ ~-0.70711, ~-0.70711, 0 ]

// The best rank-1 approximation, σ₁ u₁ v₁ᵀ:
const A1 = [ 0, 1 ].map( ( i ) => [ 0, 1, 2 ].map( ( j ) => s.get( 0 ) * U.get( i, 0 ) * VT.get( 0, j ) ) );
// A1 => [ [ 2.5, 2.5, 0 ], [ 2.5, 2.5, 0 ] ]
```

With `'economy'`, `U` is $M \times \min(M, N)$ and `VT` is $\min(M, N) \times N$, which is all you need to rebuild $A$. Each pair of singular vectors is determined only up to a joint sign: flipping both $u_k$ and $v_k$ leaves $A$ unchanged, so compare products such as $u_1 v_1^\mathsf{T}$ rather than the vectors themselves. The contents of `A` are destroyed. A positive `info` means that the bidiagonal QR iteration did not converge, and it counts the superdiagonals that did not reach zero.

The number of singular values above a tolerance, such as $\max(M, N)\,\varepsilon\,\sigma_1$, is the numerical rank. To solve a least-squares problem with the SVD, use [`dgelss`](../dgelss). For a symmetric matrix, the eigendecomposition from [`dsyev`](../dsyev) is cheaper.
