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
import dggqrf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const B = discreteUniform( N * N, -10, 10, opts );
const TAUA = discreteUniform( N, -10, 10, opts );
const TAUB = discreteUniform( N, -10, 10, opts );
const WORK = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dggqrf( 'column-major', N, N, 1, A, N, TAUA, 1, B, N, TAUB, 1, WORK );
console.log( out );

// Using the strided interface:
out = dggqrf.strided( N, N, 1, A, 1, N, 0, TAUA, 1, 0, B, 1, N, 0, TAUB, 1, 0, WORK, 1, 0 );
console.log( out );
