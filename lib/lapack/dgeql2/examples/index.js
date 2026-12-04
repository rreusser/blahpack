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
import dgeql2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const M = 3;
const N = 3;
const A = discreteUniform( M * N, -10, 10, opts );
const TAU = new Float64Array( Math.min( M, N ) );
const WORK = new Float64Array( N );

// Compute the QL factorization (column-major):
const info = dgeql2( 'column-major', M, N, A, M, TAU, 1, WORK );
console.log( info );
console.log( A );
console.log( TAU );
