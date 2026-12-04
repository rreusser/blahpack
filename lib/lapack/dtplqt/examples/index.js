/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtplqt from './../lib/index.js';

// Lower triangular M-by-M matrix A (column-major):
const A = new Float64Array([
	2.0,
	0.5,
	0.25,
	0.1,
	0.0,
	3.0,
	0.75,
	0.2,
	0.0,
	0.0,
	4.0,
	0.3,
	0.0,
	0.0,
	0.0,
	5.0
]);

// Pentagonal M-by-N matrix B with l=2 lower-trapezoidal trailing columns (column-major):
const B = new Float64Array([
	1.0,
	0.3,
	0.7,
	0.2,
	0.5,
	1.1,
	0.4,
	0.3,
	0.25,
	0.6,
	1.2,
	0.4,
	0.0,
	0.2,
	0.9,
	1.3,
	0.0,
	0.0,
	0.0,
	0.6
]);

// Block reflector storage T: rows = mb, columns = M (concatenation of per-panel mb-by-ib blocks)
const mb = 2;
const T = new Float64Array( mb * 4 );

// Workspace: at least mb*M doubles
const WORK = new Float64Array( mb * 4 );

const info = dtplqt( 'column-major', 4, 5, 2, mb, A, 4, B, 4, T, mb, WORK );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
