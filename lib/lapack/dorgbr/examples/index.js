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
import dorgbr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const TAU = discreteUniform( N, -10, 10, opts );
const WORK = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dorgbr( 'row-major', 'apply-Q', N, N, N, A, N, TAU, 1, WORK );
console.log( out );

// Using the strided interface:
out = dorgbr.strided( 'apply-Q', N, N, N, A, N, 1, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out );
