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
import { reinterpret } from '../../../util.js';
import zhetrf from './../../zhetrf/lib/index.js';
import zhetrs from './../../zhetrs/lib/index.js';
import zherfs from './../lib/index.js';

// 3x3 Hermitian matrix A (column-major) and right-hand side b = A*[1,1,1]:
const N = 3;
const nrhs = 1;
const A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
const B = new Complex128Array( [ 5.0, -1.0, 6.0, 3.0, 6.0, -2.0 ] );

// Factor A and solve A*X = B:
const AF = new Complex128Array( reinterpret( A, 0 ) );
const IPIV = new Int32Array( N );
zhetrf( 'column-major', 'upper', N, AF, N, IPIV, 1, null );
const X = new Complex128Array( reinterpret( B, 0 ) );
zhetrs( 'column-major', 'upper', N, nrhs, AF, N, IPIV, 1, X, N );

const FERR = new Float64Array( nrhs );
const BERR = new Float64Array( nrhs );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( N );

// Using the standard interface:
let info = zherfs( 'column-major', 'upper', N, nrhs, A, N, AF, N, IPIV, 1, B, N, X, N, FERR, 1, BERR, 1, WORK, RWORK );
console.log( 'info:', info, 'X:', reinterpret( X, 0 ), 'FERR:', FERR, 'BERR:', BERR );

// Using the strided interface:
info = zherfs.strided( 'upper', N, nrhs, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( 'info:', info, 'X:', reinterpret( X, 0 ), 'FERR:', FERR, 'BERR:', BERR );
