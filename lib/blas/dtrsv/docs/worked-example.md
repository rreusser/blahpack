`dtrsv` solves $Tx = b$ (or $T^\mathsf{T}x = b$) for a triangular matrix $T$ by substitution, overwriting $b$ with $x$. It is the second half of every direct solve: after a Cholesky or LU factorization, $Ax = b$ becomes one or two triangular solves. Below, forward substitution with a lower-triangular $L$ recovers $x = (1, 2, 3)$ from $b = Lx = (2, 7, 17)$.

The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads the result with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dtrsv from '@rreusser/blahpack/blas/dtrsv/ndarray';

const L = array( [
	[ 2, 0, 0 ],
	[ 1, 3, 0 ],
	[ 4, -1, 5 ]
] );
const b = array( [ 2, 7, 17 ] );

dtrsv( 'lower', 'no-transpose', 'non-unit', L, b );
ndarray2array( b );
// returns [ 1, 2, 3 ]
```

Only the `'lower'` triangle of `L` is read. For the unit lower factor of an LU factorization from [`dgetrf`](../../lapack/dgetrf), pass `'unit'`: the diagonal is taken as ones and never read, so it can hold $U$'s diagonal. For several right-hand sides, use [`dtrsm`](../dtrsm).
