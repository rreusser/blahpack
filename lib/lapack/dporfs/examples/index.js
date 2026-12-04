/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpotrf from './../../dpotrf/lib/index.js';
import dpotrs from './../../dpotrs/lib/index.js';
import dporfs from './../lib/index.js';

// Symmetric positive definite matrix A = [ 4, 1, 0; 1, 5, 2; 0, 2, 6 ] (column-major):
const N = 3;
const nrhs = 1;
const A = new Float64Array( [ 4.0, 1.0, 0.0, 1.0, 5.0, 2.0, 0.0, 2.0, 6.0 ] );

// Right-hand side b = A * [ 1, 1, 1 ]^T:
const B = new Float64Array( [ 5.0, 8.0, 8.0 ] );

// Factor A = U^T * U and compute an initial solution X:
const AF = new Float64Array( A );
const X = new Float64Array( B );
dpotrf( 'column-major', 'upper', N, AF, N );
dpotrs( 'column-major', 'upper', N, nrhs, AF, N, X, N );

const FERR = new Float64Array( nrhs );
const BERR = new Float64Array( nrhs );
const WORK = new Float64Array( 3 * N );
const IWORK = new Int32Array( N );

// Using the standard interface (refine X and compute error bounds):
let info = dporfs( 'column-major', 'upper', N, nrhs, A, N, AF, N, B, N, X, N, FERR, 1, BERR, 1, WORK, IWORK );
console.log( info, X, FERR, BERR );

// Using the strided interface:
info = dporfs.strided( 'upper', N, nrhs, A, 1, N, 0, AF, 1, N, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, X, FERR, BERR );
