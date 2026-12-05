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
import dlascl from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );

// Scale A by cto/cfrom = 2 (standard interface):
dlascl( 'row-major', 'general', 0, 0, 1.0, 2.0, N, N, A, N );
console.log( A ); // eslint-disable-line no-console

// Undo the scaling (strided interface):
dlascl.strided( 'general', 0, 0, 2.0, 1.0, N, N, A, N, 1, 0 );
console.log( A ); // eslint-disable-line no-console
