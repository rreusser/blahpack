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
import dtrttf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const ARF = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dtrttf( 'row-major', 'no-transpose', 'upper', N, A, N, ARF, 1 );
console.log( out );

// Using the strided interface:
out = dtrttf.strided( 'no-transpose', 'upper', N, A, N, 1, 0, ARF, 1, 0 );
console.log( out );
