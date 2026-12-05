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
import zsytf2 from './../../zsytf2/lib/index.js';
import zsytrs2 from './../lib/index.js';

const N = 3;
const nrhs = 1;
const WORK = new Complex128Array( N );

// Factor the complex symmetric matrix A (column-major) with zsytf2:
const A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 3.0, 0.0, 2.0, 0.0, -4.0, 0.0, 5.0, -1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 0.0 ] );
const IPIV = new Int32Array( N );
zsytf2( 'column-major', 'upper', N, A, N, IPIV, 1 );

// Solve A*X = B, where B = A * [ 1, 1, 1 ]^T, using the standard interface:
let B = new Complex128Array( [ 6.0, 1.0, 3.0, -1.0, 14.0, -1.0 ] );
let info = zsytrs2( 'column-major', 'upper', N, nrhs, A, N, IPIV, 1, B, N, WORK );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( B, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
B = new Complex128Array( [ 6.0, 1.0, 3.0, -1.0, 14.0, -1.0 ] );
info = zsytrs2.strided( 'upper', N, nrhs, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, WORK, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( B, 0 ) ); // eslint-disable-line no-console
