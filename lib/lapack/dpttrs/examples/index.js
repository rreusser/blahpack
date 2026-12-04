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
import dpttrs from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const B = discreteUniform( N * N, -10, 10, opts );
const d = discreteUniform( N, -10, 10, opts );
const e = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dpttrs( 'column-major', N, N, d, 1, e, 1, B, N );
console.log( out );

// Using the strided interface:
out = dpttrs.strided( N, N, d, 1, 0, e, 1, 0, B, N, 1, 0 );
console.log( out );
