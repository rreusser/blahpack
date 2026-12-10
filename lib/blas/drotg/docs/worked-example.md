`drotg` constructs the Givens rotation that maps $(a, b)$ onto the axis:

$$
\begin{bmatrix} c & s \\ -s & c \end{bmatrix} \begin{bmatrix} a \\ b \end{bmatrix} = \begin{bmatrix} r \\ 0 \end{bmatrix}, \qquad c^2 + s^2 = 1.
$$

Zeroing one entry at a time this way is how QR factorizations of banded, Hessenberg and other sparse matrices avoid touching the zeros already there. For $(a, b) = (3, 4)$ the rotation has $r = 5$, $c = 3/5$ and $s = 4/5$. `drotg` has no ndarray form; its four scalars are passed as length-1 `Float64Array`s:

```js
import drotg from '@rreusser/blahpack/blas/drotg';

const a = new Float64Array( [ 3 ] );
const b = new Float64Array( [ 4 ] );
const c = new Float64Array( 1 );
const s = new Float64Array( 1 );

drotg( a, b, c, s );

const [ r, z, cos, sin ] = [ a[ 0 ], b[ 0 ], c[ 0 ], s[ 0 ] ];
// r => 5
// cos => 0.6
// sin => 0.8
// z => ~1.66667
```

`a` is overwritten by $r$ and `b` by $z$, a single number from which $c$ and $s$ can be recovered (here $z = 1/c$, since $|b| \ge |a|$). To apply the rotation to two whole rows of a matrix, pass `c` and `s` to [`drot`](../drot).
