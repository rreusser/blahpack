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
import dla_wwaddw from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};

const N = 5;
const x = uniform( N, -10.0, 10.0, opts );
const y = uniform( N, -1.0e-10, 1.0e-10, opts );
const w = uniform( N, -1.0, 1.0, opts );

dla_wwaddw( N, x, 1, y, 1, w, 1 );
console.log( x ); // eslint-disable-line no-console
console.log( y ); // eslint-disable-line no-console
