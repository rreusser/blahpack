/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgeqrt from './../lib/index.js';

// Column-major 4x3 matrix.
const A = new Float64Array( [ 2.0, 1.0, 3.0, 1.0, 1.0, 4.0, 2.0, 3.0, 3.0, 2.0, 5.0, 1.0 ] ); // eslint-disable-line max-len

// T is nb-by-min(M,N) = 2-by-3.
const T = new Float64Array( 6 );

// WORK must hold at least nb*N = 2*3 = 6 elements.
const WORK = new Float64Array( 12 );

// Using the standard interface (column-major):
let info = dgeqrt( 'column-major', 4, 3, 2, A, 4, T, 2, WORK );
console.log( info );

// Using the strided interface:
info = dgeqrt.strided( 4, 3, 2, A, 1, 4, 0, T, 1, 2, 0, WORK, 1, 0 );
console.log( info );
