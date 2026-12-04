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
import zgbsv from './../lib/index.js';

// 4x4 complex tridiagonal matrix (kl=ku=1) in column-major band storage with LDAB = 2*kl+ku+1 = 4:
const N = 4;
const kl = 1;
const ku = 1;
const LDAB = 4;

// Solve A*x = b with b = A*[1,1,1,1]^T:

// Using the standard interface:
let AB = new Complex128Array( [
	0.0, 0.0, 0.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 0.0, 0.0
] );
let B = new Complex128Array( [ 3.0, 0.0, 2.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
let IPIV = new Int32Array( N );
let info = zgbsv( 'column-major', N, kl, ku, 1, AB, LDAB, IPIV, 1, B, N );
console.log( info, reinterpret( B, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
AB = new Complex128Array( [
	0.0, 0.0, 0.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 0.0, 0.0
] );
B = new Complex128Array( [ 3.0, 0.0, 2.0, 0.0, 2.0, 0.0, 3.0, 0.0 ] );
IPIV = new Int32Array( N );
info = zgbsv.strided( N, kl, ku, 1, AB, 1, LDAB, 0, IPIV, 1, 0, B, 1, N, 0 );
console.log( info, reinterpret( B, 0 ) ); // eslint-disable-line no-console
