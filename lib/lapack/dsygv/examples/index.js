/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsygv from './../lib/index.js';

// Generalized symmetric-definite eigenproblem A*x = lambda*B*x (itype = 1),
// with A symmetric and B symmetric positive definite (column-major):
const N = 3;
const dataA = [ 4.0, 1.0, 2.0, 1.0, 3.0, 0.5, 2.0, 0.5, 5.0 ];
const dataB = [ 2.0, 0.5, 0.0, 0.5, 2.0, 0.5, 0.0, 0.5, 2.0 ];
let A = new Float64Array( dataA );
let B = new Float64Array( dataB );
const w = new Float64Array( N );
const WORK = new Float64Array( 3 * N );

// Using the standard interface:
let info = dsygv( 'column-major', 1, 'compute-vectors', 'upper', N, A, N, B, N, w, 1, WORK );
console.log( info, w, A );

// Using the strided interface:
A = new Float64Array( dataA );
B = new Float64Array( dataB );
info = dsygv.strided( 1, 'compute-vectors', 'upper', N, A, 1, N, 0, B, 1, N, 0, w, 1, 0, WORK, 1, 0 );
console.log( info, w, A );
