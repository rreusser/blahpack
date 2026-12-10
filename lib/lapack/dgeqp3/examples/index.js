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
import dgeqp3 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
const JPVT = new Int32Array( N ).fill( -1 ); // -1: every column free to pivot
const TAU = new Float64Array( N );
const WORK = new Float64Array( ( 2 * N ) + ( ( N + 1 ) * 32 ) );

// Using the standard interface:
let out = dgeqp3( 'column-major', N, N, A, N, JPVT, 1, TAU, 1, null );
console.log( out, JPVT );

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
JPVT.fill( -1 );
out = dgeqp3.strided( N, N, A, N, 1, 0, JPVT, 1, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out, JPVT );
