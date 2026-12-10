`dlange` returns one of four norms of a general $M \times N$ matrix $A$: the largest entry $\max_{ij} |a_{ij}|$, the one-norm $\lVert A \rVert_1$ (largest column sum of $|a_{ij}|$), the infinity norm $\lVert A \rVert_\infty$ (largest row sum) or the Frobenius norm $\lVert A \rVert_F = \sqrt{\sum_{ij} a_{ij}^2}$.

Its usual job is supplying $\lVert A \rVert$ to a condition estimator such as [`dgecon`](../dgecon), before the factorization overwrites $A$. For

$$
A = \begin{bmatrix} 1 & -4 & 4 \\ -1 & 1 & 1 \end{bmatrix}
$$

the column sums are $2, 5, 5$, the row sums are $9, 3$ and the squares add up to $36$. The input is built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array):

```js
import array from '@stdlib/ndarray-array';
import dlange from '@rreusser/blahpack/lapack/dlange/ndarray';

const A = array( [
	[ 1, -4, 4 ],
	[ -1, 1, 1 ]
] );

dlange( 'max', 2, A );
// returns 4

dlange( 'one-norm', 2, A );
// returns 5

dlange( 'inf-norm', 2, A );
// returns 9

dlange( 'frobenius', 2, A );
// returns 6
```

The norm is returned and `A` is left unchanged. The row count $M$ is passed separately from `A` because `A` keeps at least one row even when $M = 0$, in which case the result is `0`. Note that `'max'` is not a matrix norm in the strict sense (it is not submultiplicative); use `'one-norm'` or `'inf-norm'` for condition numbers.
