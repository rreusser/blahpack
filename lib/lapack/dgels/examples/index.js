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
import dgels from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
let B = discreteUniform( N * N, -10, 10, opts );
const WORK = new Float64Array( N + ( N * 32 ) );

// Using the standard interface:
let out = dgels( 'row-major', 'no-transpose', N, N, N, A, N, B, N, null );
console.log( out );

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
B = discreteUniform( N * N, -10, 10, opts );
out = dgels.strided( 'no-transpose', N, N, N, A, N, 1, 0, B, N, 1, 0, WORK, 1, 0 );
console.log( out );
