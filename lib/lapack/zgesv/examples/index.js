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
import zgesv from './../lib/index.js';

const N = 3;

// Column-major, nonsingular 3-by-3 complex matrix (interleaved re/im):
const A0 = [ 4.0, 1.0, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 5.0, 2.0, 1.0, 1.0, 2.0, 1.0, 1.0, -1.0, 6.0, 0.0 ];
const B0 = [ 7.0, 1.0, 7.0, 1.0, 9.0, 0.0 ];

// Using the standard interface (solve A*X = B):
let A = new Complex128Array( A0 );
let B = new Complex128Array( B0 );
let IPIV = new Int32Array( N );
let out = zgesv( 'column-major', N, 1, A, N, IPIV, 1, B, N );
console.log( out, reinterpret( B, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( A0 );
B = new Complex128Array( B0 );
IPIV = new Int32Array( N );
out = zgesv.strided( N, 1, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0 );
console.log( out, reinterpret( B, 0 ) ); // eslint-disable-line no-console
