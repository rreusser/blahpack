/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dstevx from './../lib/index.js';

// Symmetric tridiagonal matrix with diagonal `d` and subdiagonal `e`:
const N = 3;
let d = new Float64Array( [ 4.0, 4.0, 4.0 ] );
let e = new Float64Array( [ 1.0, 1.0 ] );
const M = new Int32Array( 1 );
const w = new Float64Array( N );
let Z = new Float64Array( N * N );
const WORK = new Float64Array( 5 * N );
const IWORK = new Int32Array( 5 * N );
const IFAIL = new Int32Array( N );

// Using the standard interface:
let info = dstevx( 'column-major', 'compute-vectors', 'all', N, d, 1, e, 1, 0.0, 0.0, 0, N - 1, 0.0, M, w, 1, Z, N, WORK, IWORK, IFAIL, 1 );
console.log( info, M[ 0 ], w, Z );

// Using the strided interface:
d = new Float64Array( [ 4.0, 4.0, 4.0 ] );
e = new Float64Array( [ 1.0, 1.0 ] );
Z = new Float64Array( N * N );
info = dstevx.strided( 'compute-vectors', 'all', N, d, 1, 0, e, 1, 0, 0.0, 0.0, 0, N - 1, 0.0, M, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
console.log( info, M[ 0 ], w, Z );
