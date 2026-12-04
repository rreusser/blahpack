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
import zsysv from './../lib/index.js';

// Solve A*X = B for a column-major complex symmetric 3x3 matrix A (upper triangle referenced):
const N = 3;
const NRHS = 1;
const dataA = [ 4.0, 1.0, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 5.0, 0.5, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 6.0, 2.0 ];
const dataB = [ 7.0, 0.0, 7.0, 1.0, 9.0, -1.0 ];
let A = new Complex128Array( dataA );
let B = new Complex128Array( dataB );
const IPIV = new Int32Array( N );
const WORK = new Complex128Array( N );

// Using the standard interface:
let info = zsysv( 'column-major', 'upper', N, NRHS, A, N, IPIV, 1, B, N, WORK );
console.log( info, B );

// Using the strided interface:
A = new Complex128Array( dataA );
B = new Complex128Array( dataB );
info = zsysv.strided( 'upper', N, NRHS, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, WORK, 1, 0 );
console.log( info, B );
