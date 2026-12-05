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
import zlaqhe from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const s = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
const equed = [ '' ];
let out = zlaqhe( 'column-major', 'upper', N, A, N, s, 1, 1, 1, equed );
console.log( out, equed[ 0 ] );

// Using the strided interface:
out = zlaqhe.strided( 'upper', N, A, N, 1, 0, s, 1, 0, 1, 1, equed );
console.log( out, equed[ 0 ] );
