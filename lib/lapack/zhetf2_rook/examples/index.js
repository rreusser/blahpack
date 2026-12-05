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
import zhetf2Rook from './../lib/index.js';

const N = 3;
const A = new Complex128Array([
	4,
	0,
	1,
	-2,
	3,
	1,
	0,
	0,
	5,
	0,
	2,
	-1,
	0,
	0,
	0,
	0,
	7,
	0
]);
const IPIV = new Int32Array( N );

let info = zhetf2Rook( 'column-major', 'lower', N, A, N, IPIV, 1 );
console.log( info );

info = zhetf2Rook.strided( 'lower', N, A, 1, N, 0, IPIV, 1, 0 );
console.log( info );
