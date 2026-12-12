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
import zheevr from './../lib/index.js';

// All eigenvalues and eigenvectors of a 3x3 Hermitian matrix A (column-major):
const N = 3;
let A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
const m = new Int32Array( 1 );
const w = new Float64Array( N );
const Z = new Complex128Array( N * N );
const ISUPPZ = new Int32Array( 2 * N );
const WORK = new Complex128Array( 64 * N );
const RWORK = new Float64Array( 24 * N );
const IWORK = new Int32Array( 10 * N );

// Using the standard interface:
let info = zheevr( 'column-major', 'compute-vectors', 'all', 'upper', N, A, N, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, Z, N, ISUPPZ, 1, WORK, RWORK, IWORK );
console.log( 'info:', info, 'm:', m[ 0 ], 'eigenvalues:', w );

// Using the strided interface:
A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
info = zheevr.strided( 'compute-vectors', 'all', 'upper', N, A, 1, N, 0, 0.0, 0.0, 0, N - 1, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0 );
console.log( 'info:', info, 'm:', m[ 0 ], 'eigenvalues:', w );
