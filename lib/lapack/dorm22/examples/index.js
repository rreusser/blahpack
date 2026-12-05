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
import dorm22 from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};

const M = 5;
const N = 4;
const n1 = 3;
const n2 = 2;

const Q = uniform( M * M, -1.0, 1.0, opts );
const C = uniform( M * N, -1.0, 1.0, opts );
const WORK = uniform( M * N, 0.0, 1.0, opts );

const info = dorm22( 'column-major', 'left', 'no-transpose', M, N, n1, n2, Q, M, C, M, WORK );
console.log( info ); // eslint-disable-line no-console
console.log( C ); // eslint-disable-line no-console
