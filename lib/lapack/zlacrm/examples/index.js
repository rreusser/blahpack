/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlacrm from './../lib/index.js';

const M = 3;
const N = 3;

const A = new Complex128Array([
	1.0,
	2.0,
	3.0,
	-1.0,
	0.5,
	4.0,
	-2.0,
	1.0,
	0.0,
	3.0,
	2.5,
	-0.5,
	1.5,
	-2.5,
	4.0,
	1.0,
	-1.0,
	2.0
]);
const B = new Float64Array([
	1.0,
	0.0,
	0.0,
	0.0,
	2.0,
	0.0,
	0.0,
	0.0,
	0.5
]);
const C = new Complex128Array( M * N );
const RWORK = new Float64Array( 2 * M * N );

zlacrm( 'column-major', M, N, A, M, B, N, C, M, RWORK );
console.log( C ); // eslint-disable-line no-console
