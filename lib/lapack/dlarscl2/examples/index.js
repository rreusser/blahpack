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
import dlarscl2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const X = discreteUniform( N * N, -10, 10, opts );
const d = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlarscl2( 'row-major', N, N, d, 1, X, N );
console.log( out );

// Using the strided interface:
out = dlarscl2.strided( N, N, d, 1, 0, X, N, 1, 0 );
console.log( out );
