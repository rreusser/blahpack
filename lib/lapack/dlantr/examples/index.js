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
import dlantr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const WORK = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlantr( 'column-major', 'one-norm', 'upper', 'non-unit', N, N, A, N, WORK );
console.log( out );

// Using the strided interface:
out = dlantr.strided( 'one-norm', 'upper', 'non-unit', N, N, A, 1, N, 0, WORK, 1, 0 );
console.log( out );
