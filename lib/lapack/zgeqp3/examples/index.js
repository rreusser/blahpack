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
import zgeqp3 from './../lib/index.js';
import { computeWorkSize } from './../lib/base.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const JPVT = new Int32Array( N ).fill( -1 ); // -1: every column free to pivot
const TAU = new Complex128Array( N );
const WORK = new Complex128Array( computeWorkSize( N, N ) );
const RWORK = new Float64Array( 2 * N );

// Using the standard interface:
let out = zgeqp3( 'row-major', N, N, A, N, JPVT, 1, TAU, 1, null, null );
console.log( out, JPVT );

// Using the strided interface:
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
JPVT.fill( -1 );
out = zgeqp3.strided( N, N, A, N, 1, 0, JPVT, 1, 0, TAU, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( out, JPVT );
