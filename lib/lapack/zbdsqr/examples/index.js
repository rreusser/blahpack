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
import zbdsqr from './../lib/index.js';

// Singular values and (complex) vectors of a 3x3 real upper bidiagonal matrix:
const N = 3;

// Using the standard interface (VT, U and C start as the identity):
let d = new Float64Array( [ 4.0, 3.0, 2.0 ] );
let e = new Float64Array( [ 1.0, 0.5 ] );
let VT = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
let U = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
let C = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
let RWORK = new Float64Array( 4 * N );
let info = zbdsqr( 'row-major', 'upper', N, N, N, N, d, 1, e, 1, VT, N, U, N, C, N, RWORK );
console.log( info, d, reinterpret( VT, 0 ), reinterpret( U, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
d = new Float64Array( [ 4.0, 3.0, 2.0 ] );
e = new Float64Array( [ 1.0, 0.5 ] );
VT = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
U = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
C = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
RWORK = new Float64Array( 4 * N );
info = zbdsqr.strided( 'upper', N, N, N, N, d, 1, 0, e, 1, 0, VT, N, 1, 0, U, N, 1, 0, C, N, 1, 0, RWORK, 1, 0 );
console.log( info, d, reinterpret( VT, 0 ), reinterpret( U, 0 ) ); // eslint-disable-line no-console
