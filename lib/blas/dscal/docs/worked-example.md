`dscal` computes $x \leftarrow \alpha x$, scaling a vector in place. The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dscal from '@rreusser/blahpack/blas/dscal/ndarray';

const x = array( [ 1, -2, 3 ] );

dscal( 0.5, x );
ndarray2array( x );
// returns [ 0.5, -1, 1.5 ]
```

`dscal` overwrites `x` with the result and returns it. To add the scaled vector to another, use [`daxpy`](../daxpy).
