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
import zgbtf2 from './../lib/index.js';

// 4x4 complex tridiagonal matrix (kl=ku=1) in column-major band storage with LDAB = 2*kl+ku+1 = 4:
const N = 4;
const kl = 1;
const ku = 1;
const LDAB = 4;

// Using the standard interface:
let AB = new Complex128Array( [
	0.0, 0.0, 0.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 0.0, 0.0
] );
let IPIV = new Int32Array( N );
let info = zgbtf2( 'column-major', N, N, kl, ku, AB, LDAB, IPIV, 1 );
console.log( info, reinterpret( AB, 0 ), IPIV ); // eslint-disable-line no-console

// Using the strided interface:
AB = new Complex128Array( [
	0.0, 0.0, 0.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, -1.0, 0.0,
	0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 0.0, 0.0
] );
IPIV = new Int32Array( N );
info = zgbtf2.strided( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
console.log( info, reinterpret( AB, 0 ), IPIV ); // eslint-disable-line no-console
