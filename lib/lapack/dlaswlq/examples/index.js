/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaswlq from './../lib/index.js';

// 3-by-8 column-major matrix (M <= N).
const M = 3;
const N = 8;
const mb = 2;
const nb = 4;
const A = new Float64Array([
	5.0,
	0.5,
	0.333,
	0.5,
	6.0,
	0.5,
	0.333,
	0.5,
	7.0,
	0.25,
	0.333,
	0.5,
	0.2,
	0.25,
	0.333,
	0.167,
	0.2,
	0.25,
	0.143,
	0.167,
	0.2,
	0.125,
	0.143,
	0.167
]);

// T storage: mb-by-(M * Number_of_row_blocks); Number_of_row_blocks = ceil((N-M)/(nb-M)) = 5.
const T = new Float64Array( mb * M * 5 );
const WORK = new Float64Array( mb * M );

const info = dlaswlq( 'column-major', M, N, mb, nb, A, M, T, mb, WORK );
console.log( 'info = %d', info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
