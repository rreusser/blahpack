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
import { reinterpret } from '../../../util.js';
import zlarft from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const K = 2;
const V = new Complex128Array( discreteUniform( 2 * N * K, -10, 10, opts ) );
const TAU = new Complex128Array( discreteUniform( 2 * K, -1, 1, opts ) );
let T = new Complex128Array( K * K );

// Using the standard interface:
zlarft( 'column-major', 'forward', 'columnwise', N, K, V, N, TAU, 1, T, K );
console.log( reinterpret( T, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
T = new Complex128Array( K * K );
zlarft.strided( 'forward', 'columnwise', N, K, V, 1, N, 0, TAU, 1, 0, T, 1, K, 0 );
console.log( reinterpret( T, 0 ) ); // eslint-disable-line no-console
