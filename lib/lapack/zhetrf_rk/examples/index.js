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
import zhetrfrk from './../lib/index.js';

// Build a 4x4 Hermitian matrix (lower triangle, column-major, complex interleaved).

// Diagonal is real; off-diagonal pairs are mirror conjugates.
const A = new Complex128Array([
	4,
	0,
	1,
	-2,
	3,
	1,
	0.5,
	-0.5,
	0,
	0,
	5,
	0,
	2,
	-1,
	1,
	2,
	0,
	0,
	0,
	0,
	7,
	0,
	3,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	6,
	0
]);
const e = new Complex128Array( 4 );
const IPIV = new Int32Array( 4 );

const info = zhetrfrk( 'column-major', 'lower', 4, A, 4, e, 1, IPIV, 1, null );

console.log( 'info = ' + info ); // eslint-disable-line no-console
console.log( 'IPIV = ' + IPIV.toString() ); // eslint-disable-line no-console
