`daxpy` computes $y \leftarrow \alpha x + y$, adding a multiple of one vector to another in place. The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import daxpy from '@rreusser/blahpack/blas/daxpy/ndarray';

const x = array( [ 1, 2, 3 ] );
const y = array( [ 10, 20, 30 ] );

daxpy( 2, x, y );
ndarray2array( y );
// returns [ 12, 24, 36 ]
```

`daxpy` overwrites `y` with the result and returns it; `x` is unchanged. To scale a vector without adding it to another, use [`dscal`](../dscal).
