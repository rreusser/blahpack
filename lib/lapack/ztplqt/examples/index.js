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
import ztplqt from './../lib/index.js';

// Lower triangular complex M-by-M matrix A (column-major); each consecutive pair is (re, im).
const A = new Complex128Array([
	2.0,
	0.1,
	0.5,
	-0.2,
	0.25,
	0.1,
	0.1,
	0.2,
	0.0,
	0.0,
	3.0,
	0.3,
	0.75,
	-0.1,
	0.2,
	0.1,
	0.0,
	0.0,
	0.0,
	0.0,
	4.0,
	0.2,
	0.3,
	-0.3,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	5.0,
	0.4
]);

// Pentagonal complex M-by-N matrix B with l=2 lower-trapezoidal trailing columns (column-major):
const B = new Complex128Array([
	1.0,
	0.3,
	0.3,
	-0.1,
	0.7,
	0.2,
	0.2,
	0.1,
	0.5,
	0.2,
	1.1,
	0.4,
	0.4,
	-0.2,
	0.3,
	0.0,
	0.25,
	-0.1,
	0.6,
	0.1,
	1.2,
	0.3,
	0.4,
	0.2,
	0.0,
	0.0,
	0.2,
	-0.2,
	0.9,
	0.1,
	1.3,
	-0.4,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	0.6,
	0.2
]);

// Block reflector storage T: rows = mb, columns = M (concatenation of per-panel mb-by-ib blocks).
const mb = 2;
const T = new Complex128Array( mb * 4 );

// Workspace: at least mb*M complex elements.
const WORK = new Complex128Array( mb * 4 );

const info = ztplqt( 'column-major', 4, 5, 2, mb, A, 4, B, 4, T, mb, WORK );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
