/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtrevc3 from './../lib/index.js';

// Upper triangular matrix T in Schur canonical form (column-major):
const N = 3;
const T = new Float64Array( [ 1.0, 0.0, 0.0, 2.0, 3.0, 0.0, 4.0, 5.0, 6.0 ] );
const SELECT = new Uint8Array( N );
const M = new Int32Array( 1 );
const WORK = new Float64Array( 3 * N );

// Using the standard interface (compute all right eigenvectors):
let VL = new Float64Array( N * N );
let VR = new Float64Array( N * N );
let info = dtrevc3( 'column-major', 'right', 'all', SELECT, 1, N, T, N, VL, N, VR, N, N, M, WORK );
console.log( info, M[ 0 ], VR );

// Using the strided interface:
VL = new Float64Array( N * N );
VR = new Float64Array( N * N );
info = dtrevc3.strided( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, M, WORK, 1, 0 );
console.log( info, M[ 0 ], VR );
