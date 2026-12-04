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
import dgetrs from './../../dgetrs/lib/index.js';
import dgerfs from './../lib/index.js';

const N = 3;
const NRHS = 1;

// Column-major, diagonally dominant matrix:
const A = new Float64Array( [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 6.0 ] );
const B = new Float64Array( [ 7.0, 7.0, 9.0 ] );

// Factor A = P*L*U and solve A*X = B:
const AF = new Float64Array( A );
const IPIV = new Int32Array( N );
dgetrf( 'column-major', N, N, AF, N, IPIV, 1 );
const X = new Float64Array( B );
dgetrs( 'column-major', 'no-transpose', N, NRHS, AF, N, IPIV, 1, X, N );

const FERR = new Float64Array( NRHS );
const BERR = new Float64Array( NRHS );

// Using the standard interface:
let info = dgerfs( 'column-major', 'no-transpose', N, NRHS, A, N, AF, N, IPIV, 1, B, N, X, N, FERR, 1, BERR, 1, null, null );
console.log( info, X, FERR, BERR ); // eslint-disable-line no-console

// Using the strided interface:
const WORK = new Float64Array( 3 * N );
const IWORK = new Int32Array( N );
info = dgerfs.strided( 'no-transpose', N, NRHS, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, X, FERR, BERR ); // eslint-disable-line no-console
