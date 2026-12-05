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
import zgerqf from './../lib/index.js';

// Define a 4-by-3 complex matrix in column-major layout (interleaved re/im):
const A = new Complex128Array([
	1.0,
	0.5,
	2.0,
	1.0,
	3.0,
	1.5,
	4.0,
	2.0,
	0.5,
	1.0,
	1.0,
	0.5,
	1.5,
	1.0,
	2.0,
	1.5,
	1.0,
	0.0,
	2.0,
	0.5,
	3.0,
	1.0,
	4.0,
	1.5
]);
const TAU = new Complex128Array( 3 );
const WORK = new Complex128Array( 256 );

const info = zgerqf( 'column-major', 4, 3, A, 4, TAU, 1, WORK );
console.log( info ); // eslint-disable-line no-console
