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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlasr from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );

// Cosines and sines of the N-1 plane rotations ( c[k]^2 + s[k]^2 = 1 ):
const c = new Float64Array( [ 0.6, 0.8 ] );
const s = new Float64Array( [ 0.8, 0.6 ] );

// Using the standard interface (apply P = P(2)*P(1) from the left):
zlasr( 'row-major', 'left', 'variable', 'forward', N, N, c, 1, s, 1, A, N );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Using the strided interface (apply the same rotations in backward order, P = P(1)*P(2)):
zlasr.strided( 'left', 'variable', 'backward', N, N, c, 1, 0, s, 1, 0, A, N, 1, 0 );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
