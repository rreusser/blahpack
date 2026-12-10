`dpotrf` computes the Cholesky factorization $A = LL^\mathsf{T}$ of a symmetric positive definite (SPD) matrix $A$, where $L$ is lower triangular with a positive diagonal. With `'upper'` it computes $A = U^\mathsf{T}U$ instead.

**Example: correlated Gaussian samples.** You want random pairs $x = (x_1, x_2)$ with covariance

$$
\Sigma = \begin{bmatrix} 4 & 2 \\ 2 & 2 \end{bmatrix}.
$$

Draw $z$ with independent standard normal entries and set $x = Lz$. Then $\operatorname{cov}(x) = L \operatorname{cov}(z) L^\mathsf{T} = LL^\mathsf{T} = \Sigma$. Here the factor is exact:

$$
L = \begin{bmatrix} 2 & 0 \\ 1 & 1 \end{bmatrix}.
$$

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dpotrf from '@rreusser/blahpack/lapack/dpotrf/ndarray';

const S = array( [
	[ 4, 2 ],
	[ 2, 2 ]
] );

const { info } = dpotrf( 'lower', S );
// info => 0

// L overwrites the lower triangle; the upper triangle is untouched:
ndarray2array( S );
// returns [ [ 2, 2 ], [ 1, 1 ] ]

// Map one standard normal draw z to a correlated sample x = L z.
// (z is fixed here; in practice it comes from a random generator.)
const z = [ 0.5, -1 ];
const x = [
	S.get( 0, 0 ) * z[ 0 ],
	( S.get( 1, 0 ) * z[ 0 ] ) + ( S.get( 1, 1 ) * z[ 1 ] )
];
// x => [ 1, -0.5 ]
```

`dpotrf` also tests whether a symmetric matrix is positive definite. This is a cheap and reliable test, because the factorization fails exactly when the matrix is not SPD. The matrix below has eigenvalues $3$ and $-1$:

```js
const M = array( [
	[ 1, 2 ],
	[ 2, 1 ]
] );

const { info: infoM } = dpotrf( 'lower', M );
// infoM => 2
```

A positive `info` $= i$ means the leading $i \times i$ block of $A$ is not positive definite: here $\det M = 1 - 4 < 0$, so the second step fails. The factor is then incomplete and should not be used. With `'lower'`, only the lower triangle of `A` is read and overwritten; the strictly upper triangle keeps its input values, so zero it before using `A` as a full $L$.

To solve $AX = B$ with the factor, pass it to [`dpotrs`](../dpotrs) (or do both steps at once with [`dposv`](../dposv)). For $x = Lz$ on many vectors, use [`dtrmv`](../../blas/dtrmv) or [`dtrmm`](../../blas/dtrmm). For a matrix that is only positive semidefinite, use the pivoted [`dpstrf`](../dpstrf).
