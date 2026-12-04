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
import zsytrf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const IPIV = new Int32Array( N );

// Using the standard interface:
let out = zsytrf( 'column-major', 'upper', N, A, N, IPIV, 1, null );
console.log( out );

A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );

// Using the strided interface:
out = zsytrf.strided( 'upper', N, A, 1, N, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, N * 64 ) ), 1, 0 );
console.log( out );
