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
import zgerq2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
let TAU = new Complex128Array( N );
const WORK = new Complex128Array( N );

// Using the standard interface:
let out = zgerq2( 'column-major', N, N, A, N, TAU, 1, WORK );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
TAU = new Complex128Array( N );
out = zgerq2.strided( N, N, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out ); // eslint-disable-line no-console
