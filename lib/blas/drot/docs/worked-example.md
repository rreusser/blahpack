`drot` applies a plane rotation to the pairs $(x_i, y_i)$: $x_i \leftarrow c\,x_i + s\,y_i$ and $y_i \leftarrow c\,y_i - s\,x_i$.

Applied to two rows of a matrix with the $(c, s)$ from [`drotg`](../drotg), it zeros the first entry of the second row, one step of a Givens QR factorization. Here the rows are $(5, 13, 0)$ and $(12, 0, 13)$; [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) builds them and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) reads them back.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import drotg from '@rreusser/blahpack/blas/drotg';
import drot from '@rreusser/blahpack/blas/drot/ndarray';

const c = new Float64Array( 1 );
const s = new Float64Array( 1 );
drotg( new Float64Array( [ 5 ] ), new Float64Array( [ 12 ] ), c, s );

const x = array( [ 5, 13, 0 ] );
const y = array( [ 12, 0, 13 ] );
drot( x, y, c[ 0 ], s[ 0 ] );

ndarray2array( x );
// returns [ 13, 5, 12 ]

ndarray2array( y );
// returns [ 0, -12, 5 ]
```

Both rows are overwritten in place: `x` now starts with $r = \sqrt{5^2 + 12^2} = 13$, and the first entry of `y` is `0`. The rotation is orthogonal, so each column keeps its length ($13^2 + 0^2 = 5^2 + 12^2$). In floating point the zeroed entry is usually only roundoff-small (with $(3, 4)$ it is about $-4 \times 10^{-16}$), so a QR code stores an exact zero there itself.
