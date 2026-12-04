/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zsytrfrk from './../lib/index.js';

// Build a 4x4 complex symmetric matrix (lower triangle, column-major):

// A = [ 4+0.5i  1+2i    3-i     0.5+0.5i ;

//       1+2i    5-0.5i  2+i     1-2i     ;

//       3-i     2+i     7+i     3+0i     ;

//       0.5+0.5i 1-2i   3+0i    6-i      ]
const A = new Complex128Array([
	4,
	0.5,
	1,
	2,
	3,
	-1,
	0.5,
	0.5,
	0,
	0,
	5,
	-0.5,
	2,
	1,
	1,
	-2,
	0,
	0,
	0,
	0,
	7,
	1,
	3,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	6,
	-1
]);
const e = new Complex128Array( 4 );
const IPIV = new Int32Array( 4 );

const info = zsytrfrk( 'column-major', 'lower', 4, A, 4, e, 1, IPIV, 1, null );

console.log( 'info = ' + info ); // eslint-disable-line no-console
console.log( 'IPIV = ' + IPIV.toString() ); // eslint-disable-line no-console
