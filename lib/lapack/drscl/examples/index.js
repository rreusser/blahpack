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
import drscl from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const x = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = drscl( N, 1, x, 1 );
console.log( out );

// Using the strided interface:
out = drscl.strided( N, 1, x, 1, 0 );
console.log( out );
