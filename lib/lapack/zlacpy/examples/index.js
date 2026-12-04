/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlacpy from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );

// Using the standard interface (copy the upper triangle):
let B = new Complex128Array( N * N );
zlacpy( 'row-major', 'upper', N, N, A, N, B, N );
console.log( reinterpret( B, 0 ) ); // eslint-disable-line no-console

// Using the strided interface (copy all of `A`):
B = new Complex128Array( N * N );
zlacpy.strided( 'all', N, N, A, N, 1, 0, B, N, 1, 0 );
console.log( reinterpret( B, 0 ) ); // eslint-disable-line no-console
