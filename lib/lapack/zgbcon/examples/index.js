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
import zgbtrf from './../../zgbtrf/lib/index.js';
import zgbcon from './../lib/index.js';

// 4x4 complex tridiagonal matrix (kl=ku=1) in column-major band storage with LDAB = 2*kl+ku+1 = 4:
const N = 4;
const kl = 1;
const ku = 1;
const LDAB = 4;
const anorm = 6.0; // 1-norm of the original matrix

// Using the standard interface:
let AB = new Complex128Array( [
	0.0, 0.0, 0.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 0.0, 0.0
] );
let IPIV = new Int32Array( N );
const rcond = new Float64Array( 1 );
zgbtrf( 'column-major', N, N, kl, ku, AB, LDAB, IPIV, 1 );
let info = zgbcon( 'column-major', 'one-norm', N, kl, ku, AB, LDAB, IPIV, 1, anorm, rcond, null, null );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
AB = new Complex128Array( [
	0.0, 0.0, 0.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 0.0, 0.0
] );
IPIV = new Int32Array( N );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( N );
zgbtrf.strided( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
info = zgbcon.strided( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, WORK, 1, 0, RWORK, 1, 0 );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console
