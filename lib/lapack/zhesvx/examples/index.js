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
import { reinterpret } from '../../../util.js';
import zhesvx from './../lib/index.js';

const N = 3;
const nrhs = 1;
// 3x3 Hermitian matrix (column-major, interleaved real/imaginary parts):
const Avals = [ 4.0, 0.0, 1.0, 2.0, 3.0, -1.0, 1.0, -2.0, -3.0, 0.0, 2.0, 1.0, 3.0, 1.0, 2.0, -1.0, 5.0, 0.0 ];
// Right-hand side (3x1):
const Bvals = [ 1.0, 0.0, 2.0, 1.0, -1.0, 3.0 ];

// Using the standard interface:
const A = new Complex128Array( Avals );
const B = new Complex128Array( Bvals );
let AF = new Complex128Array( N * N );
let X = new Complex128Array( N * nrhs );
let IPIV = new Int32Array( N );
let rcond = new Float64Array( 1 );
let FERR = new Float64Array( nrhs );
let BERR = new Float64Array( nrhs );
let info = zhesvx( 'column-major', 'not-factored', 'upper', N, nrhs, A, N, AF, N, IPIV, 1, B, N, X, N, rcond, FERR, 1, BERR, 1, null, null );
console.log( info, rcond[ 0 ] );
console.log( reinterpret( X, 0 ) );

// Using the strided interface:
AF = new Complex128Array( N * N );
X = new Complex128Array( N * nrhs );
IPIV = new Int32Array( N );
rcond = new Float64Array( 1 );
FERR = new Float64Array( nrhs );
BERR = new Float64Array( nrhs );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( N );
info = zhesvx.strided( 'not-factored', 'upper', N, nrhs, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
console.log( info, rcond[ 0 ] );
console.log( reinterpret( X, 0 ) );
