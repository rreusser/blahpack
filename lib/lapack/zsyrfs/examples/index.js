/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zsytrf from './../../zsytrf/lib/index.js';
import zsytrs from './../../zsytrs/lib/index.js';
import zsyrfs from './../lib/index.js';

const N = 3;
const NRHS = 1;

// Column-major complex symmetric matrix (upper triangle referenced):
const A = new Complex128Array( [ 4.0, 1.0, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 5.0, 0.5, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 6.0, 2.0 ] );
const B = new Complex128Array( [ 7.0, 0.0, 7.0, 1.0, 9.0, -1.0 ] );

// Factor A = U*D*U^T and solve A*X = B:
const AF = new Complex128Array( A );
const IPIV = new Int32Array( N );
zsytrf( 'column-major', 'upper', N, AF, N, IPIV, 1, new Complex128Array( N * 32 ) );
const X = new Complex128Array( B );
zsytrs( 'column-major', 'upper', N, NRHS, AF, N, IPIV, 1, X, N );

const FERR = new Float64Array( NRHS );
const BERR = new Float64Array( NRHS );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( N );

// Using the standard interface:
let info = zsyrfs( 'column-major', 'upper', N, NRHS, A, N, AF, N, IPIV, 1, B, N, X, N, FERR, 1, BERR, 1, WORK, RWORK );
console.log( info, X, FERR, BERR );

// Using the strided interface:
info = zsyrfs.strided( 'upper', N, NRHS, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( info, X, FERR, BERR );
