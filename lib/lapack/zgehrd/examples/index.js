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
import zgehrd from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const TAU = new Complex128Array( N - 1 );
const WORK = new Complex128Array( N );

// Using the standard interface:
let out = zgehrd( 'column-major', N, 0, N - 1, A, N, TAU, 1, WORK );
console.log( out );

// Using the strided interface:
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
out = zgehrd.strided( N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out );
