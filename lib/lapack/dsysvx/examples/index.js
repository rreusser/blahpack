/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsysvx from './../lib/index.js';

const N = 3;
const nrhs = 1;

// Symmetric matrix A (column-major); B = A * [ 1, 1, 1 ]^T:
let A = new Float64Array( [ 4.0, 1.0, 2.0, 1.0, 5.0, 3.0, 2.0, 3.0, 6.0 ] );
let B = new Float64Array( [ 7.0, 9.0, 11.0 ] );
let AF = new Float64Array( N * N );
let X = new Float64Array( N * nrhs );
let IPIV = new Int32Array( N );
let rcond = new Float64Array( 1 );
let FERR = new Float64Array( nrhs );
let BERR = new Float64Array( nrhs );
let WORK = new Float64Array( 3 * N );
let IWORK = new Int32Array( N );

// Using the standard interface:
let info = dsysvx( 'column-major', 'not-factored', 'upper', N, nrhs, A, N, AF, N, IPIV, 1, B, N, X, N, rcond, FERR, 1, BERR, 1, WORK, IWORK );
console.log( info ); // eslint-disable-line no-console
console.log( X ); // eslint-disable-line no-console
console.log( rcond[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
A = new Float64Array( [ 4.0, 1.0, 2.0, 1.0, 5.0, 3.0, 2.0, 3.0, 6.0 ] );
B = new Float64Array( [ 7.0, 9.0, 11.0 ] );
AF = new Float64Array( N * N );
X = new Float64Array( N * nrhs );
IPIV = new Int32Array( N );
rcond = new Float64Array( 1 );
FERR = new Float64Array( nrhs );
BERR = new Float64Array( nrhs );
WORK = new Float64Array( 3 * N );
IWORK = new Int32Array( N );
info = dsysvx.strided( 'not-factored', 'upper', N, nrhs, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( X ); // eslint-disable-line no-console
