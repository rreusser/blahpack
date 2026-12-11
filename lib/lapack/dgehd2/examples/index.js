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
import dgehd2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
const TAU = discreteUniform( N, -10, 10, opts );
const WORK = new Float64Array( N );

// Using the standard interface:
let out = dgehd2( 'row-major', N, 0, N - 1, A, N, TAU, 1, null );
console.log( out );

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
out = dgehd2.strided( N, 0, N - 1, A, N, 1, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out );
