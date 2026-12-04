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
import dpttrf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const d = discreteUniform( N, -10, 10, opts );
const e = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dpttrf( N, d, 1, e, 1 );
console.log( out );

// Using the strided interface:
out = dpttrf.strided( N, d, 1, 0, e, 1, 0 );
console.log( out );
