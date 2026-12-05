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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlahr2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const K = 1;
const nb = 2;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const tau = new Complex128Array( nb );
const T = new Complex128Array( nb * nb );
const Y = new Complex128Array( N * nb );

// Using the standard interface:
zlahr2( 'column-major', N, K, nb, A, N, tau, 1, T, nb, Y, N );
console.log( tau );

// Using the strided interface:
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
zlahr2.strided( N, K, nb, A, 1, N, 0, tau, 1, 0, T, 1, nb, 0, Y, 1, N, 0 );
console.log( tau );
