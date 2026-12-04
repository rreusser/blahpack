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
import dggsvd3 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
let B = discreteUniform( N * N, -10, 10, opts );
const U = new Float64Array( N * N );
const V = new Float64Array( N * N );
const Q = new Float64Array( N * N );
const ALPHA = new Float64Array( N );
const BETA = new Float64Array( N );
const K = new Int32Array( 1 );
const L = new Int32Array( 1 );

// Caller-provided workspaces (the generous WORK size covers the subroutines' needs):
const WORK = new Float64Array( 256 );
const IWORK = new Int32Array( N );

// Using the standard interface:
let out = dggsvd3( 'column-major', 'compute-U', 'compute-V', 'compute-Q', N, N, N, K, L, A, N, B, N, ALPHA, 1, BETA, 1, U, N, V, N, Q, N, WORK, IWORK );
console.log( out, K[ 0 ], L[ 0 ], ALPHA, BETA ); // eslint-disable-line no-console

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
B = discreteUniform( N * N, -10, 10, opts );
out = dggsvd3.strided( 'compute-U', 'compute-V', 'compute-Q', N, N, N, K, L, A, 1, N, 0, B, 1, N, 0, ALPHA, 1, 0, BETA, 1, 0, U, 1, N, 0, V, 1, N, 0, Q, 1, N, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( out, K[ 0 ], L[ 0 ], ALPHA, BETA ); // eslint-disable-line no-console
