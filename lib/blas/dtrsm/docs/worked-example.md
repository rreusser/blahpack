`dtrsm` solves $\operatorname{op}(A)\,X = \alpha B$ (or $X \operatorname{op}(A) = \alpha B$) for $X$, where $A$ is triangular and $B$ holds many right-hand sides, overwriting $B$ with $X$.

**Example: the two solves after a Cholesky factorization.** With $M = LL^\mathsf{T}$ and $L = \begin{bmatrix} 2 & 0 \\ 1 & 3 \end{bmatrix}$, so $M = \begin{bmatrix} 4 & 2 \\ 2 & 10 \end{bmatrix}$, solve $MX = B$ for two right-hand sides at once: first $LY = B$, then $L^\mathsf{T}X = Y$. The inputs are built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and the result is read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dtrsm from '@rreusser/blahpack/blas/dtrsm/ndarray';

const L = array( [ [ 2, 0 ], [ 1, 3 ] ] );
const B = array( [ [ 2, 10 ], [ -8, 14 ] ] );

dtrsm( 'left', 'lower', 'no-transpose', 'non-unit', 1.0, L, B );
ndarray2array( B );
// returns [ [ 1, 5 ], [ -3, 3 ] ]

dtrsm( 'left', 'lower', 'transpose', 'non-unit', 1.0, L, B );
ndarray2array( B );
// returns [ [ 1, 2 ], [ -1, 1 ] ]
```

Each call overwrites `B` (and returns it): first with $Y$, then with the solution $X$, whose columns solve $Mx = b$ for the two columns of the original $B$. Only the lower triangle of `L` is read. [`dpotrs`](../../lapack/dpotrs) does both solves for a factor from [`dpotrf`](../../lapack/dpotrf); for a single right-hand side, use [`dtrsv`](../dtrsv).
