`dorgqr` forms the $M \times N$ matrix $Q$ with orthonormal columns, $Q^\mathsf{T} Q = I$, from the Householder reflectors that [`dgeqrf`](../dgeqrf) leaves in $A$ and `TAU`.

**Example: an orthonormal basis for two vectors.** Factor

$$
A = \begin{bmatrix} 1 & 3 \\ 1 & 1 \\ 1 & 1 \\ 1 & 3 \end{bmatrix}
$$

with `dgeqrf`, then form $Q$. Its columns span the same plane as the columns of $A$; up to sign they are $\tfrac{1}{2}(1, 1, 1, 1)$ and $\tfrac{1}{2}(1, -1, -1, 1)$. The [`dgeqrf`](../dgeqrf) example tells the full story.

The example builds its input with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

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
const { TAU } = dgeqrf( A );

const { info } = dorgqr( A, TAU );
// info => 0
ndarray2array( A );
// returns [ [ -0.5, 0.5 ], [ -0.5, -0.5 ], [ -0.5, -0.5 ], [ -0.5, 0.5 ] ]

// The columns are orthonormal, QᵀQ = I:
const QtQ = [ 0, 1 ].map( ( i ) => [ 0, 1 ].map( ( j ) => [ 0, 1, 2, 3 ].reduce( ( s, k ) => s + ( A.get( k, i ) * A.get( k, j ) ), 0 ) ) );
// QtQ => [ [ 1, 0 ], [ 0, 1 ] ]
```

`A` is overwritten by $Q$. Its number of columns $N$ may be less than $M$ but must be at least the number of reflectors $K$ (the length of `TAU`); with $N = M$ you get the full square orthogonal matrix. The signs of the columns follow the signs of $R$'s diagonal from `dgeqrf`, which LAPACK does not make positive. The returned `info` is always 0.

To apply $Q$ or $Q^\mathsf{T}$ to another matrix without forming $Q$, use [`dormqr`](../dormqr), which is cheaper.
