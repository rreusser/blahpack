/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrf from './../../dsytrf/lib/index.js';
import dsytrs from './../../dsytrs/lib/index.js';
import dsyrfs from './../lib/index.js';

const N = 3;
const NRHS = 1;

// Column-major symmetric matrix (upper triangle referenced):
const A = new Float64Array( [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 6.0 ] );
const B = new Float64Array( [ 7.0, 7.0, 9.0 ] );

// Factor A = U*D*U^T and solve A*X = B:
const AF = new Float64Array( A );
const IPIV = new Int32Array( N );
dsytrf( 'column-major', 'upper', N, AF, N, IPIV, 1, new Float64Array( N * 32 ) );
const X = new Float64Array( B );
dsytrs( 'column-major', 'upper', N, NRHS, AF, N, IPIV, 1, X, N );

const FERR = new Float64Array( NRHS );
const BERR = new Float64Array( NRHS );
const WORK = new Float64Array( 3 * N );
const IWORK = new Int32Array( N );

// Using the standard interface:
let info = dsyrfs( 'column-major', 'upper', N, NRHS, A, N, AF, N, IPIV, 1, B, N, X, N, FERR, 1, BERR, 1, WORK, IWORK );
console.log( info, X, FERR, BERR );

// Using the strided interface:
info = dsyrfs.strided( 'upper', N, NRHS, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, X, FERR, BERR );
