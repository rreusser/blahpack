/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytf2Rook from './../lib/index.js';

const N = 4;
const A = new Float64Array([
	2,
	-1,
	0,
	0,
	0,
	2,
	-1,
	0,
	0,
	0,
	2,
	-1,
	0,
	0,
	0,
	2
]);
const IPIV = new Int32Array( N );

// Using the standard interface:
let info = dsytf2Rook( 'column-major', 'lower', N, A, N, IPIV, 1 );
console.log( info );

// Using the strided interface:
info = dsytf2Rook.strided( 'lower', N, A, 1, N, 0, IPIV, 1, 0 );
console.log( info );
