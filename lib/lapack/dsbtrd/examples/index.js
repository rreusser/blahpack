/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsbtrd from './../lib/index.js';

// 4x4 symmetric band matrix with KD=2, lower storage:
//   3  1  2  0
//   1  4  1  2
//   2  1  5  1
//   0  2  1  6
const AB = new Float64Array( [
	3.0, 1.0, 2.0, // col 1: diag, sub1, sub2
	4.0, 1.0, 2.0, // col 2
	5.0, 1.0, 0.0, // col 3
	6.0, 0.0, 0.0  // col 4
] );
const d = new Float64Array( 4 );
const e = new Float64Array( 3 );
const Q = new Float64Array( 16 );
const WORK = new Float64Array( 4 );

dsbtrd( 'column-major', 'initialize', 'lower', 4, 2, AB, 3, d, 1, e, 1, Q, 4, WORK );

console.log( 'Diagonal (d):', d );
console.log( 'Off-diagonal (e):', e );
console.log( 'Q:', Q );
