/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaexc from './../lib/index.js';

// 3x3 upper triangular matrix in Schur form (column-major):
let T = new Float64Array( [ 1.0, 0.0, 0.0, 2.0, 4.0, 0.0, 3.0, 5.0, 6.0 ] );

// Orthogonal matrix Q (identity):
let Q = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
const WORK = new Float64Array( 3 );

// Using the standard interface (swap the 1x1 blocks at rows 1 and 2):
let info = dlaexc( 'column-major', true, 3, T, 3, Q, 3, 0, 1, 1, WORK );
console.log( 'info = %d', info );
console.log( T );
console.log( Q );

// Using the strided interface:
T = new Float64Array( [ 1.0, 0.0, 0.0, 2.0, 4.0, 0.0, 3.0, 5.0, 6.0 ] );
Q = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
info = dlaexc.strided( true, 3, T, 1, 3, 0, Q, 1, 3, 0, 0, 1, 1, WORK, 1, 0 );
console.log( 'info = %d', info );
console.log( T );
console.log( Q );
