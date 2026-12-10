`dsyev` computes all eigenvalues $\lambda$, and optionally the eigenvectors $z$, of a real symmetric matrix $A$, so that $Az = \lambda z$.

**Example: principal axes of a covariance matrix.** Suppose two measured quantities have variances 5 and 2 and covariance 2:

$$
C = \begin{bmatrix} 5 & 2 \\ 2 & 2 \end{bmatrix}
$$

The eigenvectors of $C$ are the principal axes of the data (the directions that principal component analysis finds), and each eigenvalue is the variance along its axis. Here $\det(C - \lambda I) = \lambda^2 - 7\lambda + 6 = (\lambda - 1)(\lambda - 6)$, so the variances along the axes are 1 and 6. The axes are $(1, -2)/\sqrt{5}$ and $(2, 1)/\sqrt{5}$.

The code below uses [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) to build the input and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) to read the results.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dsyev from '@rreusser/blahpack/lapack/dsyev/ndarray';

const C = array( [ [ 5, 2 ], [ 2, 2 ] ] );

const { info, w } = dsyev( 'compute-vectors', 'upper', C );
// info => 0

// The eigenvalues (variances along the axes), in ascending order:
ndarray2array( w );
// returns [ 1, 6 ]

// The eigenvectors overwrite `C`, one per column:
ndarray2array( C );
// returns [ [ ~0.44721, ~-0.89443 ], [ ~-0.89443, ~-0.44721 ] ]
```

The eigenvalues in `w` are in ascending order, so the last column of `C` is the major axis. It came out as $-(2, 1)/\sqrt{5}$: each eigenvector is determined only up to sign, and its negation is just as valid. The columns have unit length and are orthogonal. The eigenvalues sum to the trace, $1 + 6 = 5 + 2$, so the major axis carries $6/7$ of the total variance. With `'upper'`, only the upper triangle of the input is read; with `'no-vectors'`, that triangle is destroyed instead of holding the eigenvectors. A positive `info` means the QR iteration failed to converge.

If you need only some of the eigenvalues, use [`dsyevx`](../dsyevx) or [`dsyevr`](../dsyevr). For the generalized problem $Az = \lambda Bz$ with $B$ positive definite, use [`dsygv`](../dsygv).
