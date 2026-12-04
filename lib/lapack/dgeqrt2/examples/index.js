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
import dgeqrt2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const M = 4;
const N = 3;
const A = discreteUniform( M * N, -10, 10, opts );
const T = new Float64Array( N * N );

// Using the standard interface (column-major):
let out = dgeqrt2( 'column-major', M, N, A, M, T, N );
console.log( out );

// Using the strided interface:
out = dgeqrt2.strided( M, N, A, 1, M, 0, T, 1, N, 0 );
console.log( out );
