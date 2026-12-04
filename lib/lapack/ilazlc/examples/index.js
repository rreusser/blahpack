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
import ilazlc from './../lib/index.js';

const M = 3;
const N = 3;

// 3-by-3 complex matrix (row-major, interleaved re/im) whose last row and last column are zero:
const A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 0.0, 0.0, 3.0, -1.0, 4.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );

// Using the standard interface (index of the last non-zero column):
let out = ilazlc( 'row-major', M, N, A, N );
console.log( out );

// Using the strided interface:
out = ilazlc.strided( M, N, A, N, 1, 0 );
console.log( out );
