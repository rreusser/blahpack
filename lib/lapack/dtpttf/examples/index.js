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
import dtpttf from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const AP = discreteUniform( N, -10, 10, opts );
const ARF = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = dtpttf( 'column-major', 'no-transpose', 'upper', N, AP, ARF, 1 );
console.log( out );

// Using the strided interface:
out = dtpttf.strided( 'no-transpose', 'upper', N, AP, 1, 0, ARF, 1, 0 );
console.log( out );
