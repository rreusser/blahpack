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
import dlabrd from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const X = discreteUniform( N * N, -10, 10, opts );
const Y = discreteUniform( N * N, -10, 10, opts );
const d = discreteUniform( N, -10, 10, opts );
const e = discreteUniform( N, -10, 10, opts );
const TAUQ = discreteUniform( N, -10, 10, opts );
const TAUP = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlabrd( 'row-major', N, N, N, A, N, d, 1, e, 1, TAUQ, 1, TAUP, 1, X, N, Y, N );
console.log( out );

// Using the strided interface:
out = dlabrd.strided( N, N, N, A, N, 1, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, X, N, 1, 0, Y, N, 1, 0 );
console.log( out );
