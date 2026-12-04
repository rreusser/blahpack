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
import dlarf1l from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const C = discreteUniform( N * N, -10, 10, opts );
const v = discreteUniform( N, -10, 10, opts );
const WORK = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlarf1l( 'row-major', 'left', N, N, v, 1, 1.0, C, N, WORK );
console.log( out );

// Using the strided interface:
out = dlarf1l.strided( 'left', N, N, v, 1, 0, 1.0, C, N, 1, 0, WORK, 1, 0 );
console.log( out );
