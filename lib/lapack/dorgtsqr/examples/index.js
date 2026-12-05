/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlatsqr from './../../dlatsqr/lib/index.js';
import dorgtsqr from './../lib/index.js';

// 8-by-3 column-major matrix:
const M = 8;
const N = 3;
const mb = 4;
const nb = 2;
const A = new Float64Array([
	5.0,
	0.5,
	0.333,
	0.25,
	0.2,
	0.167,
	0.143,
	0.125,
	0.5,
	6.0,
	0.5,
	0.333,
	0.25,
	0.2,
	0.167,
	0.143,
	0.333,
	0.5,
	7.0,
	0.5,
	0.333,
	0.25,
	0.2,
	0.167
]);

// T storage: nb-by-(N * Number_of_row_blocks); Number_of_row_blocks = ceil((M-N)/(mb-N)) = 5.
const T = new Float64Array( nb * N * 5 );
const WORK = new Float64Array( ( M + nb ) * N );

// Step 1: factor A with dlatsqr to populate the reflectors and T factors.
let info = dlatsqr( 'column-major', M, N, mb, nb, A, M, T, nb, WORK );
console.log( 'dlatsqr info = %d', info ); // eslint-disable-line no-console

// Step 2: form Q explicitly with dorgtsqr (overwriting A).
info = dorgtsqr( 'column-major', M, N, mb, nb, A, M, T, nb, WORK );
console.log( 'dorgtsqr info = %d', info ); // eslint-disable-line no-console
console.log( 'Q ='); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
