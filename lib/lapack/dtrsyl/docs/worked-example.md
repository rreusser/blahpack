`dtrsyl` solves the Sylvester equation $\operatorname{op}(A)\,X \pm X\,\operatorname{op}(B) = \text{scale} \cdot C$ for $X$, where $A$ and $B$ are upper quasi-triangular (in Schur form). For general $A$ and $B$, first reduce each to Schur form with [`dgees`](../dgees), solve the transformed equation, and transform $X$ back; with $B = A^\mathsf{T}$ and `isgn = +1` this is how the Lyapunov equation $AX + XA^\mathsf{T} = C$ is solved.

The example takes two upper triangular $2 \times 2$ matrices and a right-hand side built from $X = \begin{bmatrix} 1 & 2 \\ 3 & 4 \end{bmatrix}$, so that $AX + XB = C$. The inputs are built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and the result is read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dtrsyl from '@rreusser/blahpack/lapack/dtrsyl/ndarray';

const A = array( [ [ 1, 2 ], [ 0, 3 ] ] );
const B = array( [ [ 2, 1 ], [ 0, 4 ] ] );
const C = array( [ [ 9, 19 ], [ 15, 31 ] ] ); // A X + X B

const { info, scale } = dtrsyl( 'no-transpose', 'no-transpose', 1, A, B, C );
// info => 0
// scale => 1

ndarray2array( C );
// returns [ [ 1, 2 ], [ 3, 4 ] ]
```

`C` is overwritten by the solution, which is really $X$ of $AX + XB = \text{scale} \cdot C$: `scale` is $1$ unless it had to be reduced to keep $X$ from overflowing, in which case the solution of the original equation is $X / \text{scale}$. The solution is unique when $A$ and $-B$ (or $B$ for `isgn = -1`) share no eigenvalue; here those are $\{1, 3\}$ and $\{-2, -4\}$. `info = 1` warns that they are close and the data were perturbed.
