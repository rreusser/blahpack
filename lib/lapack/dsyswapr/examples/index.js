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
import dsyswapr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 4;
const A = discreteUniform( N * N, -10, 10, opts );

// Swap rows/columns 0 and 2 of the symmetric matrix stored in the upper triangle:
dsyswapr( 'column-major', 'upper', N, A, N, 0, 2 );
console.log( A ); // eslint-disable-line no-console
