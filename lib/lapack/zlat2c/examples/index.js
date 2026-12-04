/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex64Array from '@stdlib/array/complex64/lib/index.js';
import zlat2c from './../lib/index.js';

const N = 3;
const A = new Complex128Array( N * N );
const SA = new Complex64Array( N * N );
let i;

for ( i = 0; i < N * N; i++ ) {
	A.set( [ i + 1, ( i + 1 ) * 0.5 ], i );
}

const info = zlat2c( 'column-major', 'upper', N, A, N, SA, N );
console.log( 'info = %d', info ); // eslint-disable-line no-console
