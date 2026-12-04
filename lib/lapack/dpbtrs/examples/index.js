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
import dpbtrs from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const AB = discreteUniform( N * N, -10, 10, opts );
const B = discreteUniform( N * N, -10, 10, opts );

// Using the standard interface:
let out = dpbtrs( 'row-major', 'upper', N, 1, N, AB, N, B, N );
console.log( out );

// Using the strided interface:
out = dpbtrs.strided( 'upper', N, 1, N, AB, N, 1, 0, B, N, 1, 0 );
console.log( out );
