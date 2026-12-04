/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import dgerqf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
let TAU = new Float64Array( N );

// Using the standard interface (internally allocated workspace):
let out = dgerqf( 'column-major', N, N, A, N, TAU, 1, null );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
TAU = new Float64Array( N );
const WORK = new Float64Array( ( N * N ) + ( N * N ) );
out = dgerqf.strided( N, N, A, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out ); // eslint-disable-line no-console
