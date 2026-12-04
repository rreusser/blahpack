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
import dlagtm from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const X = discreteUniform( N * N, -10, 10, opts );
const B = discreteUniform( N * N, -10, 10, opts );
const DL = discreteUniform( N, -10, 10, opts );
const d = discreteUniform( N, -10, 10, opts );
const DU = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dlagtm( 'column-major', 'no-transpose', N, N, 1.0, DL, 1, d, 1, DU, 1, X, N, 1.0, B, N );
console.log( out );

// Using the strided interface:
out = dlagtm.strided( 'no-transpose', N, N, 1.0, DL, 1, 0, d, 1, 0, DU, 1, 0, X, N, 1, 0, 1.0, B, N, 1, 0 );
console.log( out );
