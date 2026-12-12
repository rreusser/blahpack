/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsyevx from './../lib/index.js';

// Symmetric 3x3 matrix (column-major; only the upper triangle is referenced):
const N = 3;
const data = [ 4.0, 1.0, 2.0, 1.0, 3.0, 0.5, 2.0, 0.5, 5.0 ];
let A = new Float64Array( data );
const w = new Float64Array( N );
const m = new Int32Array( 1 );
const Z = new Float64Array( N * N );
const WORK = new Float64Array( 8 * N );
const IWORK = new Int32Array( 5 * N );
const IFAIL = new Int32Array( N );

// Using the standard interface:
let info = dsyevx( 'column-major', 'compute-vectors', 'all', 'upper', N, A, N, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, Z, N, WORK, IWORK, IFAIL, 1 );
console.log( info, m[ 0 ], w, Z );

// Using the strided interface:
A = new Float64Array( data );
info = dsyevx.strided( 'compute-vectors', 'all', 'upper', N, A, 1, N, 0, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
console.log( info, m[ 0 ], w, Z );
