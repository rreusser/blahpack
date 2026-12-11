/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgehrd from './../../dgehrd/lib/index.js';
import dormhr from './../lib/index.js';

const N = 4;

// Symmetric 4-by-4 matrix (column-major):
const A = new Float64Array( [ 4.0, 1.0, 2.0, 3.0, 1.0, 5.0, 1.0, 2.0, 2.0, 1.0, 6.0, 1.0, 3.0, 2.0, 1.0, 7.0 ] );

// Workspace large enough for the blocked algorithms (block size 32):
const WORK = new Float64Array( ( N + 33 ) * 32 );

// Reduce `A` to upper Hessenberg form, H = Q^T*A*Q, storing the reflectors defining Q in `A` and `TAU`:
const TAU = new Float64Array( N - 1 );
dgehrd( 'column-major', N, 0, N - 1, A, N, TAU, 1, WORK );

// Using the standard interface (overwrites C = I with Q*C = Q):
let C = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0 ] );
let info = dormhr( 'column-major', 'left', 'no-transpose', N, N, 0, N - 1, A, N, TAU, 1, C, N, WORK );
console.log( info, C );

// Using the strided interface:
C = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0 ] );
info = dormhr.strided( 'left', 'no-transpose', N, N, 0, N - 1, A, 1, N, 0, TAU, 1, 0, C, 1, N, 0, WORK, 1, 0 );
console.log( info, C );
