/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dorbdb6 from './../lib/index.js';

// Construct an orthonormal basis Q whose columns span (e1; e1)/sqrt(2) and (e2; e2)/sqrt(2), stored as an 8-by-2 column-major matrix split into top (Q1) and bottom (Q2) halves of four rows each.
const sq2 = 1.0 / Math.sqrt( 2.0 );
const Q1 = new Float64Array( [ sq2, 0.0, 0.0, 0.0, 0.0, sq2, 0.0, 0.0 ] );
const Q2 = new Float64Array( [ sq2, 0.0, 0.0, 0.0, 0.0, sq2, 0.0, 0.0 ] );

// Vector to orthogonalize: X = (1, 2, 3, 4 | 5, 6, 7, 8)
const X1 = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
const X2 = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );

// Workspace
const WORK = new Float64Array( 2 );

dorbdb6( 'column-major', 4, 4, 2, X1, 1, X2, 1, Q1, 4, Q2, 4, WORK );

console.log( 'X1 =', Array.prototype.slice.call( X1 ) );
console.log( 'X2 =', Array.prototype.slice.call( X2 ) );
