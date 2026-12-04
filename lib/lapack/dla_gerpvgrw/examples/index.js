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
import dla_gerpvgrw from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const AF = discreteUniform( N * N, -10, 10, opts );

// Using the standard interface:
let out = dla_gerpvgrw( 'column-major', N, 1, A, N, AF, N );
console.log( out );

// Using the strided interface:
out = dla_gerpvgrw.strided( N, 1, A, N, 1, 0, AF, N, 1, 0 );
console.log( out );
