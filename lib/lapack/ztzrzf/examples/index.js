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
import ztzrzf from './../lib/index.js';

// Build a 3-by-5 upper trapezoidal complex matrix (column-major storage):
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
const TAU = new Complex128Array( 3 );
const WORK = new Complex128Array( 3 * 32 );

// Reduce to upper triangular form:
const info = ztzrzf( 'column-major', 3, 5, A, 3, TAU, 1, WORK );
console.log( 'INFO: ' + info );
