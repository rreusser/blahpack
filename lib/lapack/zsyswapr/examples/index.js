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
import { reinterpret } from '../../../util.js';
import zsyswapr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 4;
const buf = discreteUniform( 2 * N * N, -10, 10, opts );
const A = new Complex128Array( buf );

// Swap rows/columns 0 and 2 of the complex symmetric matrix stored in the upper triangle:
zsyswapr( 'column-major', 'upper', N, A, N, 0, 2 );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
