/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zherk from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const C = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );

// Using the standard interface:
let out = zherk( 'row-major', 'upper', 'no-transpose', N, N, 1.0, A, N, 1.0, C, N );
console.log( reinterpret( out, 0 ) );

// Using the strided interface:
out = zherk.strided( 'upper', 'no-transpose', N, N, 1.0, A, N, 1, 0, 1.0, C, N, 1, 0 );
console.log( reinterpret( out, 0 ) );
