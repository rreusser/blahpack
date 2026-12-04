/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import uniform from '@stdlib/random/array/uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaWwaddw from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;

// Doubled-single accumulator `x + y` (high-order part `x`, low-order part `y`) and the vector `w` to add:
const x = new Complex128Array( uniform( 2 * N, -10.0, 10.0, opts ) );
const y = new Complex128Array( N );
const w = new Complex128Array( uniform( 2 * N, -10.0, 10.0, opts ) );

// Using the standard interface:
zlaWwaddw( N, x, 1, y, 1, w, 1 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
zlaWwaddw.strided( N, x, 1, 0, y, 1, 0, w, 1, 0 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console
