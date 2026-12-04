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
import ztrsen from './../lib/index.js';

const N = 3;

// Complex upper triangular matrix T in Schur form (column-major):
const T0 = [ 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 3.0, -1.0, 0.0, 0.0, 4.0, 1.0, 5.0, 0.0, 6.0, 2.0 ];

// Identity matrix of Schur vectors:
const Q0 = [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ];

// Select the last eigenvalue to move to the leading position:
const SELECT = new Uint8Array( [ 0, 0, 1 ] );
const W = new Complex128Array( N );
const M = new Int32Array( 1 );
const s = new Float64Array( 1 );
const sep = new Float64Array( 1 );
const WORK = new Complex128Array( N * N );

// Using the standard interface:
let T = new Complex128Array( T0 );
let Q = new Complex128Array( Q0 );
let info = ztrsen( 'column-major', 'both', 'update', SELECT, 1, N, T, N, Q, N, W, 1, M, s, sep, WORK );
console.log( info, M[ 0 ], s[ 0 ], sep[ 0 ], reinterpret( W, 0 ) );

// Using the strided interface:
T = new Complex128Array( T0 );
Q = new Complex128Array( Q0 );
info = ztrsen.strided( 'both', 'update', SELECT, 1, 0, N, T, 1, N, 0, Q, 1, N, 0, W, 1, 0, M, s, sep, WORK, 1, 0 );
console.log( info, M[ 0 ], s[ 0 ], sep[ 0 ], reinterpret( W, 0 ) );
