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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarscl2 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const X = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const d = discreteUniform( N, 1, 10, opts );

// Using the standard interface:
zlarscl2( 'row-major', N, N, d, 1, X, N );
console.log( reinterpret( X, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
zlarscl2.strided( N, N, d, 1, 0, X, N, 1, 0 );
console.log( reinterpret( X, 0 ) ); // eslint-disable-line no-console
