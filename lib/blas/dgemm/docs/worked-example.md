`dgemm` computes the matrix–matrix product $C \leftarrow \alpha \operatorname{op}(A) \operatorname{op}(B) + \beta C$, where $\operatorname{op}(X)$ is $X$ or $X^\mathsf{T}$.

**Example: rotate many points at once.** Store the points $(1, 0)$, $(0, 1)$ and $(2, 2)$ as the columns of $P$; one product with the rotation by $90^\circ$, $R = \begin{bmatrix} 0 & -1 \\ 1 & 0 \end{bmatrix}$, moves them all: $C = RP$. The inputs are built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and the result is read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgemm from '@rreusser/blahpack/blas/dgemm/ndarray';

const R = array( [ [ 0, -1 ], [ 1, 0 ] ] );
const P = array( [ [ 1, 0, 2 ], [ 0, 1, 2 ] ] );
const C = array( [ [ 0, 0, 0 ], [ 0, 0, 0 ] ] );

dgemm( 'no-transpose', 'no-transpose', 1.0, R, P, 0.0, C );
ndarray2array( C );
// returns [ [ 0, -1, -2 ], [ 1, 0, 2 ] ]
```

`C` is overwritten (and returned): its columns are the rotated points $(0, 1)$, $(-1, 0)$ and $(-2, 2)$. With $\beta = 0$ the old contents of `C` are ignored; a nonzero $\beta$ accumulates into them instead. For a single point, use [`dgemv`](../dgemv).
