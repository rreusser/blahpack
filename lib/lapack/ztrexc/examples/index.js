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
import ztrexc from './../lib/index.js';

const N = 3;

// Complex upper triangular matrix T in Schur form (column-major):
const T0 = [ 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 3.0, -1.0, 0.0, 0.0, 4.0, 1.0, 5.0, 0.0, 6.0, 2.0 ];

// Identity matrix of Schur vectors:
const Q0 = [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ];

// Using the standard interface (move the first diagonal element to the last row; indices are 1-based):
let T = new Complex128Array( T0 );
let Q = new Complex128Array( Q0 );
let info = ztrexc( 'column-major', 'update', N, T, N, Q, N, 1, 3 );
console.log( info, reinterpret( T, 0 ), reinterpret( Q, 0 ) );

// Using the strided interface:
T = new Complex128Array( T0 );
Q = new Complex128Array( Q0 );
info = ztrexc.strided( 'update', N, T, 1, N, 0, Q, 1, N, 0, 1, 3 );
console.log( info, reinterpret( T, 0 ), reinterpret( Q, 0 ) );
