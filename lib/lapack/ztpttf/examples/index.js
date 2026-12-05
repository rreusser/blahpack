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
import ztpttf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;

// Random complex upper triangular matrix in standard packed format:
const AP = new Complex128Array( discreteUniform( N * ( N + 1 ), -10, 10, opts ) );

// Using the standard interface:
let ARF = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
ztpttf( 'column-major', 'no-transpose', 'upper', N, AP, ARF, 1 );
console.log( reinterpret( ARF, 0 ) );

// Using the strided interface:
ARF = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
ztpttf.strided( 'no-transpose', 'upper', N, AP, 1, 0, ARF, 1, 0 );
console.log( reinterpret( ARF, 0 ) );
