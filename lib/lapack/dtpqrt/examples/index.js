/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtpqrt from './../lib/index.js';

// Upper triangular N-by-N matrix A (column-major):
const A = new Float64Array([
	2.0,
	0.0,
	0.0,
	0.0,
	0.5,
	3.0,
	0.0,
	0.0,
	0.25,
	0.75,
	4.0,
	0.0,
	0.1,
	0.2,
	0.3,
	5.0
]);

// Pentagonal M-by-N matrix B with l=2 upper-trapezoidal trailing rows (column-major):
const B = new Float64Array([
	1.0,
	0.3,
	0.7,
	0.0,
	0.5,
	1.1,
	0.4,
	1.3,
	0.25,
	0.6,
	1.2,
	0.5,
	0.1,
	0.2,
	0.9,
	0.6
]);

// Block reflector storage T: rows = nb, columns = N (concatenation of per-panel nb-by-ib blocks)
const nb = 2;
const T = new Float64Array( nb * 4 );

// Workspace: at least nb*N doubles
const WORK = new Float64Array( nb * 4 );

const info = dtpqrt( 'column-major', 4, 4, 2, nb, A, 4, B, 4, T, nb, WORK );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
