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
import { reinterpret } from '../../../util.js';
import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import ztpttr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;

// Random complex upper triangular matrix in standard packed format:
const AP = new Complex128Array( discreteUniform( N * ( N + 1 ), -10, 10, opts ) );

// Using the standard interface:
let A = new Complex128Array( N * N );
ztpttr( 'row-major', 'upper', N, AP, A, N );
console.log( reinterpret( A, 0 ) );

// Using the strided interface:
A = new Complex128Array( N * N );
ztpttr.strided( 'upper', N, AP, 1, 0, A, N, 1, 0 );
console.log( reinterpret( A, 0 ) );
