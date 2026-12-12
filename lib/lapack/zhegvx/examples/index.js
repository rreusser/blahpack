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
import zhegvx from './../lib/index.js';

// All eigenvalues and eigenvectors of the generalized problem A*x = lambda*B*x (3x3, column-major):
const N = 3;
const itype = 1;
let A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
let B = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0 ] ); // eslint-disable-line max-len
const m = new Int32Array( 1 );
const w = new Float64Array( N );
const Z = new Complex128Array( N * N );
const WORK = new Complex128Array( 64 * N );
const RWORK = new Float64Array( 7 * N );
const IWORK = new Int32Array( 5 * N );
const IFAIL = new Int32Array( N );

// Using the standard interface:
let info = zhegvx( 'column-major', itype, 'compute-vectors', 'all', 'upper', N, A, N, B, N, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, Z, N, WORK, RWORK, IWORK, IFAIL, 1 );
console.log( 'info:', info, 'm:', m[ 0 ], 'eigenvalues:', w );

// Using the strided interface:
A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
B = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0 ] ); // eslint-disable-line max-len
info = zhegvx.strided( itype, 'compute-vectors', 'all', 'upper', N, A, 1, N, 0, B, 1, N, 0, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
console.log( 'info:', info, 'm:', m[ 0 ], 'eigenvalues:', w );
