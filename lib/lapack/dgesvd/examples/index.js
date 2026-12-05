/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesvd from './../lib/index.js';

const N = 3;
let A = new Float64Array([
	1.0,
	2.0,
	3.0,
	4.0,
	5.0,
	6.0,
	7.0,
	8.0,
	10.0
]);
let s = new Float64Array( N );
let U = new Float64Array( N * N );
let VT = new Float64Array( N * N );

// Using the standard interface (row-major):
let info = dgesvd( 'row-major', 'all-columns', 'all-rows', N, N, A, N, s, 1, U, N, VT, N, null );
console.log( 'info: %d', info );
console.log( 's: %s', s.toString() );

// Using the strided interface (column-major strides):
A = new Float64Array([
	1.0,
	4.0,
	7.0,
	2.0,
	5.0,
	8.0,
	3.0,
	6.0,
	10.0
]);
s = new Float64Array( N );
U = new Float64Array( N * N );
VT = new Float64Array( N * N );

// Workspace of at least max( 5*N, 2*N*N + 4*N ) elements for a square matrix:
const work = new Float64Array( ( 2 * N * N ) + ( 4 * N ) );
info = dgesvd.strided( 'all-columns', 'all-rows', N, N, A, 1, N, 0, s, 1, 0, U, 1, N, 0, VT, 1, N, 0, work, 1, 0 );
console.log( 'info: %d', info );
console.log( 's: %s', s.toString() );
