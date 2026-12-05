/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import zlaqge from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const r = discreteUniform( N, -10, 10, opts );
const c = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
const equed = [ '' ];
let out = zlaqge( 'column-major', N, N, A, N, r, 1, c, 1, 1, 1, 1, equed );
console.log( out, equed[ 0 ] );

// Using the strided interface:
out = zlaqge.strided( N, N, A, N, 1, 0, r, 1, 0, c, 1, 0, 1, 1, 1, equed );
console.log( out, equed[ 0 ] );
