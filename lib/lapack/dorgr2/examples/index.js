/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import { strided as dgerq2 } from './../../dgerq2/lib/index.js';
import dorgr2 from './../lib/index.js';

// 3x5 matrix in column-major order:
const M = 3;
const N = 5;
const K = 3;
const A = new Float64Array( [
	2, 1, 3,    // col 0
	1, 4, 2,    // col 1
	3, 2, 5,    // col 2
	1, 3, 2,    // col 3
	4, 2, 1     // col 4
] );
const TAU = new Float64Array( Math.min( M, N ) );
const WORK = new Float64Array( M );

// Compute the RQ factorization to populate the reflectors:
dgerq2( M, N, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );

// Reconstruct Q (M-by-N with orthonormal rows) from the reflectors:
const info = dorgr2( 'column-major', M, N, K, A, M, TAU, 1, WORK );
console.log( info );
console.log( A );
