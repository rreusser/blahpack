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
import zgeev from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const VL = new Complex128Array( N * N );
const VR = new Complex128Array( N * N );
const w = new Complex128Array( N );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( 2 * N );

// Using the standard interface:
let out = zgeev( 'column-major', 'compute-vectors', 'compute-vectors', N, A, N, w, 1, VL, N, VR, N, WORK, RWORK );
console.log( out );

// Using the strided interface:
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
out = zgeev.strided( 'compute-vectors', 'compute-vectors', N, A, N, 1, 0, w, 1, 0, VL, N, 1, 0, VR, N, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( out );
