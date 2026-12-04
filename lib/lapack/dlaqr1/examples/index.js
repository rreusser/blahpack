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
import dlaqr1 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const H = discreteUniform( N * N, -10, 10, opts );
const v = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlaqr1( 'column-major', N, H, N, 1, 1, 1, 1, v, 1 );
console.log( out );

// Using the strided interface:
out = dlaqr1.strided( N, H, N, 1, 0, 1, 1, 1, 1, v, 1, 0 );
console.log( out );
