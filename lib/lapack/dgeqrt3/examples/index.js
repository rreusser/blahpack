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
import dgeqrt3 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};

const M = 5;
const N = 3;
const A = discreteUniform( M * N, -5, 5, opts );
const T = new Float64Array( N * N );

// Recursively factor A as Q * R with the compact-WY representation:
const info = dgeqrt3( 'column-major', M, N, A, M, T, N );

console.log( 'info = ' + info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
