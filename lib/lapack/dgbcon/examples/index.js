/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgbtrf from './../../dgbtrf/lib/index.js';
import dgbcon from './../lib/index.js';

// 4x4 tridiagonal matrix (kl=ku=1) in column-major band storage with LDAB = 2*kl+ku+1 = 4:
const N = 4;
const kl = 1;
const ku = 1;
const LDAB = 4;
const anorm = 6.0; // 1-norm of the original matrix

// Using the standard interface:
let AB = new Float64Array( [
	0.0, 0.0, 4.0, -1.0,
	0.0, -1.0, 4.0, -1.0,
	0.0, -1.0, 4.0, -1.0,
	0.0, -1.0, 4.0, 0.0
] );
let IPIV = new Int32Array( N );
const rcond = new Float64Array( 1 );
dgbtrf( 'column-major', N, N, kl, ku, AB, LDAB, IPIV, 1 );
let info = dgbcon( 'column-major', 'one-norm', N, kl, ku, AB, LDAB, IPIV, 1, anorm, rcond, null, null );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
AB = new Float64Array( [
	0.0, 0.0, 4.0, -1.0,
	0.0, -1.0, 4.0, -1.0,
	0.0, -1.0, 4.0, -1.0,
	0.0, -1.0, 4.0, 0.0
] );
IPIV = new Int32Array( N );
const WORK = new Float64Array( 3 * N );
const IWORK = new Int32Array( N );
dgbtrf.strided( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
info = dgbcon.strided( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, rcond[ 0 ] ); // eslint-disable-line no-console
