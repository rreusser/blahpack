/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import zsytrf from './../../zsytrf/lib/index.js';
import zsytrs from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const B = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const IPIV = new Int32Array( N );

// Factor A (column-major) so that zsytrs can solve with it:
zsytrf( 'column-major', 'upper', N, A, N, IPIV, 1, null );

// Using the standard interface:
let out = zsytrs( 'column-major', 'upper', N, N, A, N, IPIV, 1, B, N );
console.log( out );

// Using the strided interface:
out = zsytrs.strided( 'upper', N, N, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0 );
console.log( out );
