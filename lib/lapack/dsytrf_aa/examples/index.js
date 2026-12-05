/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrfAa from './../lib/index.js';

// 4x4 symmetric positive definite matrix in column-major lower-triangular layout:
const A = new Float64Array([
	4,
	2,
	1,
	0,
	0,
	5,
	2,
	1,
	0,
	0,
	6,
	3,
	0,
	0,
	0,
	8
]);
const IPIV = new Int32Array( 4 );

const info = dsytrfAa( 'column-major', 'lower', 4, A, 4, IPIV, 1, null );

console.log( 'info: %d', info ); // eslint-disable-line no-console
console.log( 'A (factored): %s', A ); // eslint-disable-line no-console
console.log( 'IPIV: %s', IPIV ); // eslint-disable-line no-console
