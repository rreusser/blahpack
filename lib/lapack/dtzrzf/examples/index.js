/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtzrzf from './../lib/index.js';

// 3x5 upper trapezoidal matrix in column-major layout.
const M = 3;
const N = 5;
const LDA = M;
const A = new Float64Array([
	// Column 0
	4.0,
	0.0,
	0.0,

	// Column 1
	1.0,
	5.0,
	0.0,

	// Column 2
	2.0,
	1.0,
	6.0,

	// Column 3
	3.0,
	2.0,
	1.0,

	// Column 4
	1.0,
	4.0,
	2.0
]);
const TAU = new Float64Array( M );
const WORK = new Float64Array( M * 32 );

const info = dtzrzf( 'column-major', M, N, A, LDA, TAU, 1, WORK );
console.log( 'INFO: ' + info );
console.log( 'TAU: ' + TAU );
console.log( 'A (R || V): ' + A );
