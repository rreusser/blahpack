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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zggev from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
let B = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const VL = new Complex128Array( N * N );
const VR = new Complex128Array( N * N );
const ALPHA = new Complex128Array( N );
const BETA = new Complex128Array( N );

// Using the standard interface (internally allocated workspaces):
let out = zggev( 'column-major', 'compute-vectors', 'compute-vectors', N, A, N, B, N, ALPHA, 1, BETA, 1, VL, N, VR, N, null, null );
console.log( out, reinterpret( ALPHA, 0 ), reinterpret( BETA, 0 ) ); // eslint-disable-line no-console

// Using the strided interface (caller-provided workspaces):
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
B = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const WORK = new Complex128Array( N + ( N * 32 ) + 4160 ); // the optimum; the minimum is 2*N
const RWORK = new Float64Array( 8 * N );
out = zggev.strided( 'compute-vectors', 'compute-vectors', N, A, 1, N, 0, B, 1, N, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( out, reinterpret( ALPHA, 0 ), reinterpret( BETA, 0 ) ); // eslint-disable-line no-console
