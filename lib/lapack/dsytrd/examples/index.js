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
import dsytrd from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const d = discreteUniform( N, -10, 10, opts );
const e = discreteUniform( N, -10, 10, opts );
const TAU = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dsytrd( 'row-major', 'upper', N, A, N, d, 1, e, 1, TAU, 1, null );
console.log( out );

// Using the strided interface:
out = dsytrd.strided( 'upper', N, A, N, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Float64Array( Math.max( 1, N * 32 ) ), 1, 0 );
console.log( out );
