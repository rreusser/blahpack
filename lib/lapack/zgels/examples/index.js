/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import zgels from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const M = 4;
const N = 3;
const nrhs = 2;

// B is max(M,N)-by-nrhs (column-major, leading dimension M):
let A = new Complex128Array( discreteUniform( 2 * M * N, -10, 10, opts ) );
let B = new Complex128Array( discreteUniform( 2 * M * nrhs, -10, 10, opts ) );

// Using the standard interface (workspace allocated internally):
let out = zgels( 'column-major', 'no-transpose', M, N, nrhs, A, M, B, M, null );
console.log( out );

// Using the strided interface with a caller-owned workspace:
A = new Complex128Array( discreteUniform( 2 * M * N, -10, 10, opts ) );
B = new Complex128Array( discreteUniform( 2 * M * nrhs, -10, 10, opts ) );
const WORK = new Complex128Array( N + ( Math.max( N, nrhs ) * 32 ) );
out = zgels.strided( 'no-transpose', M, N, nrhs, A, 1, M, 0, B, 1, M, 0, WORK, 1, 0 );
console.log( out );
