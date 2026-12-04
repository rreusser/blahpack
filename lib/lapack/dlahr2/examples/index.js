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
import dlahr2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const tau = discreteUniform( N, -10, 10, opts );
const T = discreteUniform( N * N, -10, 10, opts );
const Y = discreteUniform( N * N, -10, 10, opts );

// Using the standard interface:
dlahr2( 'row-major', N, 1, N - 1, A, N, tau, 1, T, N, Y, N );
console.log( tau );

// Using the strided interface:
dlahr2.strided( N, 1, N - 1, A, 1, N, 0, tau, 1, 0, T, 1, N, 0, Y, 1, N, 0 );
console.log( tau );
