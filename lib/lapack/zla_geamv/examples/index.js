/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable camelcase, stdlib/require-file-extensions */

import uniform from '@stdlib/random/array/uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlaGeamv from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const realOpts = {
	'dtype': 'float64'
};

const M = 3;
const N = 3;
const A = new Complex128Array( uniform( 2 * M * N, -10.0, 10.0, realOpts ) );
const x = new Complex128Array( uniform( 2 * N, -10.0, 10.0, realOpts ) );
const y = uniform( M, -10.0, 10.0, realOpts );

zlaGeamv( 'row-major', 'no-transpose', M, N, 1.0, A, N, x, 1, 0.0, y, 1 );
console.log( y ); // eslint-disable-line no-console
