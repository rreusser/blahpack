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
import zunbdb3 from './../lib/index.js';

// Build a tall and skinny complex matrix [X11; X21] with orthonormal columns. We use M=4, P=3, Q=2 (M-P=1, the zunbdb3 partition where the lower block is the smallest dimension).
const sq3 = 1.0 / Math.sqrt( 3.0 );
const sq6 = 1.0 / Math.sqrt( 6.0 );

// X11 is 3x2 (column-major), real-valued for simplicity; X21 is 1x2 (column-major). Columns of [X11; X21] are orthonormal.
const X11 = new Complex128Array([
	sq3,
	0.0,
	sq3,
	0.0,
	sq3,
	0.0,
	sq6,
	0.0,
	sq6,
	0.0,
	-2.0 * sq6,
	0.0
]);
const X21 = new Complex128Array([
	0.0,
	0.0,
	0.0,
	0.0
]);

// Output / scalar arrays
const THETA = new Float64Array( 2 );
const PHI = new Float64Array( 1 );
const TAUP1 = new Complex128Array( 3 );
const TAUP2 = new Complex128Array( 1 );
const TAUQ1 = new Complex128Array( 2 );

// Workspace of size at least max(P, M-P-1, Q-1) = max(3, 0, 1) = 3
const WORK = new Complex128Array( 4 );

zunbdb3( 'column-major', 4, 3, 2, X11, 3, X21, 1, THETA, 1, PHI, 1, TAUP1, 1, TAUP2, 1, TAUQ1, 1, WORK );

console.log( 'THETA =', Array.prototype.slice.call( THETA ) );
console.log( 'PHI   =', Array.prototype.slice.call( PHI ) );
