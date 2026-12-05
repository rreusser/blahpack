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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlar2v from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const x = new Complex128Array( discreteUniform( 2 * N, -10, 10, opts ) );
const y = new Complex128Array( discreteUniform( 2 * N, -10, 10, opts ) );
const z = new Complex128Array( discreteUniform( 2 * N, -10, 10, opts ) );
const c = discreteUniform( N, -10, 10, opts );
const s = new Complex128Array( discreteUniform( 2 * N, -10, 10, opts ) );

// Using the standard interface:
let out = zlar2v( N, x, 1, y, 1, z, 1, c, 1, s, 1 );
console.log( out );

// Using the strided interface:
out = zlar2v.strided( N, x, 1, 0, y, 1, 0, z, 1, 0, c, 1, 0, s, 1, 0 );
console.log( out );
