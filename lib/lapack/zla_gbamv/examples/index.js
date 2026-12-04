/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable camelcase */

import uniform from '@stdlib/random/array/uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zla_gbamv from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const realOpts = {
	'dtype': 'float64'
};

const N = 4;
const KL = 1;
const KU = 1;
const LDAB = KL + KU + 1;

const AB = new Complex128Array( uniform( 2 * LDAB * N, -5.0, 5.0, realOpts ) );
const x = new Complex128Array( uniform( 2 * N, -5.0, 5.0, realOpts ) );
const y = uniform( N, -5.0, 5.0, realOpts );

zla_gbamv( 'column-major', 'no-transpose', N, N, KL, KU, 1.0, AB, LDAB, x, 1, 1.0, y, 1 );
console.log( y ); // eslint-disable-line no-console
