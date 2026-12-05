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
import zlantr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const WORK = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = zlantr( 'column-major', 'one-norm', 'upper', 'non-unit', N, N, A, N, WORK );
console.log( out );

// Using the strided interface:
out = zlantr.strided( 'one-norm', 'upper', 'non-unit', N, N, A, 1, N, 0, WORK, 1, 0 );
console.log( out );
