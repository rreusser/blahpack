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
import zgebrd from './../../zgebrd/lib/index.js';
import zungbr from './../lib/index.js';

const M = 4;
const N = 3;

// Column-major entries of a 4-by-3 complex matrix:
const data = [
	2.0, 1.0, 1.0, 0.0, 0.0, -1.0, 1.0, 2.0,
	1.0, -1.0, 3.0, 0.0, 2.0, 1.0, 0.0, 1.0,
	0.0, 2.0, 1.0, 1.0, 4.0, 0.0, -1.0, 0.0
];

// Workspace large enough for the blocked algorithms (block size 32):
const WORK = new Complex128Array( ( 4 + 33 ) * 32 );
const d = new Float64Array( N );
const e = new Float64Array( N - 1 );

// Reduce A to upper bidiagonal form, then form the left unitary factor Q (4-by-3):
let A = new Complex128Array( data );
let TAUQ = new Complex128Array( N );
let TAUP = new Complex128Array( N );
zgebrd( 'column-major', M, N, A, M, d, 1, e, 1, TAUQ, 1, TAUP, 1, WORK );

// Using the standard interface:
let info = zungbr( 'column-major', 'apply-Q', M, N, N, A, M, TAUQ, 1, WORK );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( data );
TAUQ = new Complex128Array( N );
TAUP = new Complex128Array( N );
zgebrd( 'column-major', M, N, A, M, d, 1, e, 1, TAUQ, 1, TAUP, 1, WORK );
info = zungbr.strided( 'apply-Q', M, N, N, A, 1, M, 0, TAUQ, 1, 0, WORK, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
