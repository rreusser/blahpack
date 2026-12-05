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
import zgetrf from './../../zgetrf/lib/index.js';
import zgecon from './../lib/index.js';

// Estimate the reciprocal condition number of a 3x3 complex matrix (column-major) from its LU factorization:
const N = 3;
const anorm = 4.0 + Math.sqrt( 2.0 ); // 1-norm of the original matrix
const rcond = new Float64Array( 1 );

// Using the standard interface:
let A = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 3.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0 ] );
let IPIV = new Int32Array( N );
zgetrf( 'column-major', N, N, A, N, IPIV, 1 );
let info = zgecon( 'column-major', 'one-norm', N, A, N, anorm, rcond, null, null );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 3.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0 ] );
IPIV = new Int32Array( N );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( 2 * N );
zgetrf.strided( N, N, A, 1, N, 0, IPIV, 1, 0 );
info = zgecon.strided( 'one-norm', N, A, 1, N, 0, anorm, rcond, WORK, 1, 0, RWORK, 1, 0 );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console
