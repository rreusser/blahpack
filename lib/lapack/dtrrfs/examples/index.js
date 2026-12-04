/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtrrfs from './../lib/index.js';

const N = 3;
const nrhs = 1;

// Upper triangular matrix A (column-major), right-hand side B = A*x, and the solution x = [ 1, 2, 3 ]:
const A = new Float64Array( [ 4.0, 0.0, 0.0, 1.0, 5.0, 0.0, 2.0, 1.0, 6.0 ] );
const B = new Float64Array( [ 12.0, 13.0, 18.0 ] );
const X = new Float64Array( [ 1.0, 2.0, 3.0 ] );
const FERR = new Float64Array( nrhs );
const BERR = new Float64Array( nrhs );
const WORK = new Float64Array( 3 * N );
const IWORK = new Int32Array( N );

// Using the standard interface:
let info = dtrrfs( 'column-major', 'upper', 'no-transpose', 'non-unit', N, nrhs, A, N, B, N, X, N, FERR, 1, BERR, 1, WORK, IWORK );
console.log( info, FERR, BERR );

// Using the strided interface:
info = dtrrfs.strided( 'upper', 'no-transpose', 'non-unit', N, nrhs, A, 1, N, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, FERR, BERR );
