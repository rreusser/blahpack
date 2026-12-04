/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetrf from './../../dgetrf/lib/index.js';
import dgecon from './../lib/index.js';

// Estimate the reciprocal condition number of a 3x3 matrix (column-major) from its LU factorization:
const N = 3;
const anorm = 5.0; // 1-norm of the original matrix
const rcond = new Float64Array( 1 );

// Using the standard interface:
let A = new Float64Array( [ 4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 2.0 ] );
let IPIV = new Int32Array( N );
dgetrf( 'column-major', N, N, A, N, IPIV, 1 );
let info = dgecon( 'column-major', 'one-norm', N, A, N, anorm, rcond, null, null );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
A = new Float64Array( [ 4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 2.0 ] );
IPIV = new Int32Array( N );
const WORK = new Float64Array( 4 * N );
const IWORK = new Int32Array( N );
dgetrf.strided( N, N, A, 1, N, 0, IPIV, 1, 0 );
info = dgecon.strided( 'one-norm', N, A, 1, N, 0, anorm, rcond, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console
