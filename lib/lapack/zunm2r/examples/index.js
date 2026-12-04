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
import zgeqrf from './../../zgeqrf/lib/index.js';
import zunm2r from './../lib/index.js';

const M = 4;
const N = 3;
const K = 3;

// Column-major entries of a 4-by-3 complex matrix:
const data = [
	2.0, 1.0, 1.0, 0.0, 0.0, -1.0, 1.0, 2.0,
	1.0, -1.0, 3.0, 0.0, 2.0, 1.0, 0.0, 1.0,
	0.0, 2.0, 1.0, 1.0, 4.0, 0.0, -1.0, 0.0
];

// Column-major entries of a 4-by-2 complex matrix C:
const cdata = [
	1.0, 0.0, 0.0, 1.0, 2.0, -1.0, 1.0, 1.0,
	0.0, 0.0, 1.0, 0.0, 0.0, -2.0, 3.0, 1.0
];

// Workspace large enough for the blocked algorithms (block size 32):
const WORK = new Complex128Array( ( 4 + 33 ) * 32 );

// Compute the QR factorization, which stores Q as 3 elementary reflectors:
const A = new Complex128Array( data );
const TAU = new Complex128Array( K );
zgeqrf( 'column-major', M, N, A, M, TAU, 1, WORK );

// Using the standard interface, overwrite C with Q^H * C:
let C = new Complex128Array( cdata );
let info = zunm2r( 'column-major', 'left', 'conjugate-transpose', 4, 2, K, A, M, TAU, 1, C, 4, WORK );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( C, 0 ) ); // eslint-disable-line no-console

// Using the strided interface, overwrite C with Q * C:
C = new Complex128Array( cdata );
info = zunm2r.strided( 'left', 'no-transpose', 4, 2, K, A, 1, M, 0, TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( C, 0 ) ); // eslint-disable-line no-console
