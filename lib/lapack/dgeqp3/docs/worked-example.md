`dgeqp3` computes a QR factorization with column pivoting, $AP = QR$, where at each step the remaining column of largest norm is moved to the front, so the diagonal of $R$ decreases in magnitude. A sharp drop on that diagonal reveals the numerical rank of $A$ and which columns span its range. In the matrix below the third column is the first plus twice the second, so $A$ has rank 2.

The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads a result with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgeqp3 from '@rreusser/blahpack/lapack/dgeqp3/ndarray';

const A = array( [
	[ 1, 0, 1 ],
	[ 0, 1, 2 ],
	[ 1, 1, 3 ]
] );
const JPVT = array( new Int32Array( [ -1, -1, -1 ] ) ); // -1: every column free to move

dgeqp3( A, JPVT );
ndarray2array( JPVT );
// returns [ 2, 0, 1 ]

const diag = [ Math.abs( A.get( 0, 0 ) ), Math.abs( A.get( 1, 1 ) ) ];
// diag => [ ~3.74166, ~0.92582 ]

Math.abs( A.get( 2, 2 ) ) < 1e-12;
// returns true
```

The longest column, $(1, 2, 3)$ with norm $\sqrt{14}$, goes first; what is left of the first column after removing its component along it has norm $\sqrt{6/7}$, and nothing is left of the second, so $|R_{33}|$ is roundoff. On exit `JPVT[j] = k` (0-based) says column `j` of $AP$ is column `k` of $A$, the upper triangle of `A` holds $R$, and the part below it together with `TAU` holds $Q$ as reflectors (form it with [`dorgqr`](../dorgqr)). For the unpivoted factorization see [`dgeqrf`](../dgeqrf); for least squares use [`dgelss`](../dgelss) when $A$ may be rank-deficient and [`dgels`](../dgels) when it is not; for a symmetric positive semi-definite matrix the analogue is [`dpstrf`](../dpstrf), and the SVD, [`dgesvd`](../dgesvd), gives the most reliable rank.
