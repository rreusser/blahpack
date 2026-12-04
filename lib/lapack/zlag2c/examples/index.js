/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex64Array from '@stdlib/array/complex64/lib/index.js';
import { reinterpret, reinterpret64 } from '../../../util.js';
import zlag2c from './../lib/index.js';

const M = 3;
const N = 3;
const A = new Complex128Array( M * N );
const SA = new Complex64Array( M * N );
const v = reinterpret( A, 0 );
let i;

for ( i = 0; i < 2 * M * N; i++ ) {
	v[ i ] = ( i + 1 ) * 0.5;
}
const info = zlag2c( 'column-major', M, N, A, M, SA, M );
console.log( 'info = %d', info ); // eslint-disable-line no-console
console.log( reinterpret64( SA, 0 ) ); // eslint-disable-line no-console
