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
import dlarfb from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const V = discreteUniform( N * N, -10, 10, opts );
const T = discreteUniform( N * N, -10, 10, opts );
const C = discreteUniform( N * N, -10, 10, opts );
const WORK = discreteUniform( N * N, -10, 10, opts );

// Using the standard interface:
let out = dlarfb( 'row-major', 'left', 'no-transpose', 'forward', 'columnwise', N, N, N, V, N, T, N, C, N, WORK, N );
console.log( out );

// Using the strided interface:
out = dlarfb.strided( 'left', 'no-transpose', 'forward', 'columnwise', N, N, N, V, N, 1, 0, T, N, 1, 0, C, N, 1, 0, WORK, N, 1, 0 );
console.log( out );
