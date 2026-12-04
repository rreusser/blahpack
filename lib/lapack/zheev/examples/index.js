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
import zheev from './../lib/index.js';

// Eigen-decomposition of a 3x3 Hermitian matrix A (column-major):
const N = 3;
let A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
const w = new Float64Array( N );
const WORK = new Complex128Array( 64 * N );
const RWORK = new Float64Array( ( 3 * N ) - 2 );

// Using the standard interface:
let info = zheev( 'column-major', 'compute-vectors', 'upper', N, A, N, w, 1, WORK, RWORK );
console.log( 'info:', info, 'eigenvalues:', w );

// Using the strided interface:
A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
info = zheev.strided( 'compute-vectors', 'upper', N, A, 1, N, 0, w, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( 'info:', info, 'eigenvalues:', w );
