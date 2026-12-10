`dgels` solves an overdetermined linear system $Ax \approx b$ in the least-squares sense: it finds the $x$ that minimizes $\lVert b - Ax \rVert_2$. It uses a QR factorization of $A$, which needs $A$ to have full rank.

**Example: fit a line to three points.** No line passes through $(0, 6)$, $(1, 0)$ and $(2, 0)$. Find the line $y = c_0 + c_1 x$ that comes closest, in the sense that the sum of squared vertical misses is as small as possible. Each point gives one equation, so there are three equations in two unknowns:

$$
\begin{bmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{bmatrix}
\begin{bmatrix} c_0 \\ c_1 \end{bmatrix}
\approx
\begin{bmatrix} 6 \\ 0 \\ 0 \end{bmatrix}
$$

The normal equations $A^\mathsf{T}A\,c = A^\mathsf{T}b$ read $3c_0 + 3c_1 = 6$ and $3c_0 + 5c_1 = 0$, so the best line is $y = 5 - 3x$. Its misses at the three points are $1$, $-2$ and $1$, for a residual sum of squares of $6$.

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgels from '@rreusser/blahpack/lapack/dgels/ndarray';

const A = array( [
	[ 1, 0 ],
	[ 1, 1 ],
	[ 1, 2 ]
] );
const B = array( [ [ 6 ], [ 0 ], [ 0 ] ] );

const { info } = dgels( 'no-transpose', A, B );
// info => 0

// The first N = 2 rows of `B` hold the coefficients:
const c = [ B.get( 0, 0 ), B.get( 1, 0 ) ];
// c => [ 5, -3 ]

// The remaining rows hold the part of b that no line can reach:
const rss = B.get( 2, 0 ) * B.get( 2, 0 );
// rss => 6
```

`B` must have $\max(M, N)$ rows. On exit its first $N$ rows hold the solution. The rows after that are not the residuals themselves but they have the same length: the sum of their squares, column by column, is the residual sum of squares. `A` is overwritten by its QR factors. A positive `info` means that a diagonal entry of $R$ is exactly zero, so $A$ is rank-deficient and `B` holds no solution.

If $A$ may be rank-deficient, use [`dgelss`](../dgelss), which uses the SVD and reports the effective rank. For a fit you need to update or inspect, factor once with [`dgeqrf`](../dgeqrf).
