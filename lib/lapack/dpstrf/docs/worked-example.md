`dpstrf` computes the pivoted Cholesky factorization $P^\mathsf{T} A P = L L^\mathsf{T}$ of a symmetric positive semi-definite matrix, choosing the largest remaining diagonal entry as the pivot at each step and stopping when it falls below a tolerance. The number of steps taken is the numerical rank of $A$, so it is the cheap way to find the rank of a Gram or covariance matrix. Here $A = vv^\mathsf{T} + ww^\mathsf{T}$ with $v = (1, 2, 0)$ and $w = (0, 1, 1)$, which has rank 2.

The example builds its input with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads a result with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dpstrf from '@rreusser/blahpack/lapack/dpstrf/ndarray';

const A = array( [
	[ 1, 2, 0 ],
	[ 2, 5, 1 ],
	[ 0, 1, 1 ]
] );

const { info, rank, PIV } = dpstrf( 'lower', A, -1.0 ); // tol < 0: the default tolerance
// info => 1
// rank => 2

ndarray2array( PIV );
// returns [ 1, 2, 0 ]

const L = [ A.get( 0, 0 ), A.get( 1, 1 ) ];
// L => [ ~2.23607, ~0.89443 ]
```

The largest diagonal entry, $5$, is the first pivot, so $L_{11} = \sqrt{5}$; it leaves $1 - 4/5 = 0.2$ and $1 - 1/5 = 0.8$ on the remaining diagonal, so the third row comes next with $L_{22} = \sqrt{0.8}$, and after that nothing is left. Here `info = 1` does not mean failure: it means $A$ is rank-deficient (or not semi-definite), and the first `rank` columns of the lower triangle of `A` hold $L$. `PIV[k]` (0-based) is the row of $A$ moved to position `k`. For a positive definite matrix use [`dpotrf`](../dpotrf); for a general matrix the rank-revealing tools are [`dgeqp3`](../dgeqp3) and [`dgesvd`](../dgesvd), and [`dgelss`](../dgelss) solves rank-deficient least-squares problems.
