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
import { reinterpret } from '../../../util.js';
import zlascl from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );

// Scale A by cto/cfrom = 2 (standard interface):
zlascl( 'row-major', 'general', 0, 0, 1.0, 2.0, N, N, A, N );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Undo the scaling (strided interface):
zlascl.strided( 'general', 0, 0, 2.0, 1.0, N, N, A, N, 1, 0 );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
