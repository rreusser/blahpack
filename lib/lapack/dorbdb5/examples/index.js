/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dorbdb5 from './../lib/index.js';

// Construct an orthonormal basis Q whose two columns span (e1; e1)/sqrt(2) and (e2; e2)/sqrt(2), stored as 4-by-2 column-major matrices split into top (Q1) and bottom (Q2) halves of two rows each.
const sq2 = 1.0 / Math.sqrt( 2.0 );
const Q1 = new Float64Array( [ sq2, 0.0, 0.0, sq2 ] );
const Q2 = new Float64Array( [ sq2, 0.0, 0.0, sq2 ] );

// Vector to orthogonalize: X = (1, 2 | 3, 4)
const X1 = new Float64Array( [ 1.0, 2.0 ] );
const X2 = new Float64Array( [ 3.0, 4.0 ] );

// Workspace
const WORK = new Float64Array( 2 );

dorbdb5( 'column-major', 2, 2, 2, X1, 1, X2, 1, Q1, 2, Q2, 2, WORK );

console.log( 'X1 =', Array.prototype.slice.call( X1 ) );
console.log( 'X2 =', Array.prototype.slice.call( X2 ) );
