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
import dtprfb from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};

// Pentagonal reflector dimensions: M=4, N=3, K=2, L=1.
const V = discreteUniform( 4 * 2, -1, 1, opts );
const T = discreteUniform( 2 * 2, -1, 1, opts );
const A = discreteUniform( 2 * 3, -10, 10, opts );
const B = discreteUniform( 4 * 3, -10, 10, opts );
const WORK = discreteUniform( 2 * 3, 0, 0, opts );

// Apply the pentagonal reflector from the left using the strided interface:
dtprfb.strided( 'left', 'no-transpose', 'forward', 'columnwise', 4, 3, 2, 1, V, 1, 4, 0, T, 1, 2, 0, A, 1, 2, 0, B, 1, 4, 0, WORK, 1, 2, 0 );
console.log( A );
console.log( B );
