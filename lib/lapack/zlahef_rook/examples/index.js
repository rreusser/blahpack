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
import zlahefRook from './../lib/index.js';

const kb = new Int32Array( 1 );

const N = 4;
const nb = 8;

// Hermitian indefinite matrix (lower-triangle storage, column-major):
const A = new Complex128Array([
	4,
	0,
	1,
	0.5,
	2,
	-1,
	0.5,
	0.1,
	0,
	0,
	3,
	0,
	0.5,
	-0.2,
	1,
	0.3,
	0,
	0,
	0,
	0,
	5,
	0,
	0.2,
	-0.4,
	0,
	0,
	0,
	0,
	0,
	0,
	6,
	0
]);
const IPIV = new Int32Array( N );
const W = new Complex128Array( N * nb );

const result = zlahefRook( 'column-major', 'lower', N, nb, kb, A, N, IPIV, 1, W, N );

console.log( 'info: ' + result ); // eslint-disable-line no-console
console.log( 'kb: ' + kb[ 0 ] ); // eslint-disable-line no-console
console.log( 'IPIV: ' + IPIV.toString() ); // eslint-disable-line no-console
