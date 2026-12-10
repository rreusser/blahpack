`dger` performs the rank-1 update $A \leftarrow \alpha x y^\mathsf{T} + A$. Starting from the identity with $x = y = v$ and $\alpha = -2 / (v^\mathsf{T} v)$, it builds the Householder reflector $P = I - 2vv^\mathsf{T}/(v^\mathsf{T}v)$, which mirrors vectors across the plane orthogonal to $v$ and so maps $v$ to $-v$.

The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dger from '@rreusser/blahpack/blas/dger/ndarray';
import dgemv from '@rreusser/blahpack/blas/dgemv/ndarray';

const v = array( [ 1, 1, 0 ] ); // v^T v = 2
const P = array( [
	[ 1, 0, 0 ],
	[ 0, 1, 0 ],
	[ 0, 0, 1 ]
] );

dger( -2.0 / 2.0, v, v, P );
ndarray2array( P );
// returns [ [ 0, -1, 0 ], [ -1, 0, 0 ], [ 0, 0, 1 ] ]

// Check: P v = -v
const Pv = dgemv( 'no-transpose', 1.0, P, v, 0.0, array( [ 0, 0, 0 ] ) );
ndarray2array( Pv );
// returns [ -1, -1, 0 ]
```

`A` is overwritten with the update and returned; `x` and `y` are unchanged. For the symmetric case $x = y$, [`dsyr`](../dsyr) updates only one triangle; to apply a reflector without forming it, use [`dlarfg`](../../lapack/dlarfg) and [`dlarf`](../../lapack/dlarf).
