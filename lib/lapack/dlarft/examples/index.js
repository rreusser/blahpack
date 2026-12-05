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
import dlarft from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const V = discreteUniform( N * N, -10, 10, opts );
const T = discreteUniform( N * N, -10, 10, opts );
const TAU = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlarft( 'row-major', 'forward', 'columnwise', N, N, V, N, TAU, 1, T, N );
console.log( out );

// Using the strided interface:
out = dlarft.strided( 'forward', 'columnwise', N, N, V, N, 1, 0, TAU, 1, 0, T, N, 1, 0 );
console.log( out );
