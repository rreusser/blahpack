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
import dgeev from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
const VL = discreteUniform( N * N, -10, 10, opts );
const VR = discreteUniform( N * N, -10, 10, opts );
const WR = discreteUniform( N, -10, 10, opts );
const WI = discreteUniform( N, -10, 10, opts );
const WORK = new Float64Array( 4 * N );

// Using the standard interface:
let out = dgeev( 'column-major', 'compute-vectors', 'compute-vectors', N, A, N, WR, 1, WI, 1, VL, N, VR, N, null );
console.log( out );

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
out = dgeev.strided( 'compute-vectors', 'compute-vectors', N, A, N, 1, 0, WR, 1, 0, WI, 1, 0, VL, N, 1, 0, VR, N, 1, 0, WORK, 1, 0 );
console.log( out );
