/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlatrz from './../lib/index.js';

// 3-by-5 column-major upper trapezoidal matrix A (l = N - M = 2):
const A = new Complex128Array([
	4.0,
	0.5,
	0.0,
	0.0,
	0.0,
	0.0,
	1.0,
	-0.2,
	5.0,
	0.3,
	0.0,
	0.0,
	2.0,
	0.3,
	1.0,
	0.1,
	6.0,
	0.4,
	3.0,
	0.1,
	2.0,
	0.2,
	1.0,
	-0.2,
	1.0,
	-0.4,
	4.0,
	-0.5,
	2.0,
	0.6
]);

// Scalar factors of the M elementary reflectors:
const TAU = new Complex128Array( 3 );

// Workspace (length >= M):
const work = new Complex128Array( 3 );

// Reduce A to upper triangular form R (stored in the leading 3x3 block of A):
zlatrz( 'column-major', 3, 5, 2, A, 3, TAU, 1, work );

console.log( A ); // eslint-disable-line no-console
console.log( TAU ); // eslint-disable-line no-console
