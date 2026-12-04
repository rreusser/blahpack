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
import dla_gbrpvgrw from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const AB = discreteUniform( N * N, -10, 10, opts );
const AFB = discreteUniform( N * N, -10, 10, opts );

// Using the standard interface:
let out = dla_gbrpvgrw( 'row-major', N, N, N, 1, AB, N, AFB, N );
console.log( out );

// Using the strided interface:
out = dla_gbrpvgrw.strided( N, N, N, 1, AB, N, 1, 0, AFB, N, 1, 0 );
console.log( out );
