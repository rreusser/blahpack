/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgelqt from './../lib/index.js';

const M = 4;
const N = 6;
const mb = 2;
const k = ( M < N ) ? M : N;

// Column-major M-by-N input matrix:
const A = new Float64Array([
	3.0,
	0.5,
	0.2,
	0.4,
	0.6,
	4.0,
	0.5,
	0.3,
	0.4,
	0.7,
	3.5,
	0.5,
	0.2,
	0.3,
	0.8,
	4.5,
	0.1,
	-0.2,
	0.6,
	1.1,
	-0.3,
	0.5,
	0.1,
	-0.5
]);

// mb-by-K block triangular factor (output):
const T = new Float64Array( mb * k );

// Workspace:
const WORK = new Float64Array( mb * N );

const info = dgelqt( 'column-major', M, N, mb, A, M, T, mb, WORK );

console.log( 'info = %d', info );
console.log( A );
console.log( T );
