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
import zlasyfAa from './../lib/index.js';

// Complex symmetric 3x3 matrix (column-major lower triangle):
const A = new Complex128Array([
	4.0,
	0.5,
	1.0,
	-0.3,
	2.0,
	0.2,
	0.0,
	0.0,
	5.0,
	0.3,
	1.5,
	-0.4,
	0.0,
	0.0,
	0.0,
	0.0,
	6.0,
	-0.2
]);
const H = new Complex128Array( 9 );
const WORK = new Complex128Array( 3 );
const IPIV = new Int32Array( 3 );

zlasyfAa( 'column-major', 'lower', 1, 3, 3, A, 3, IPIV, 1, H, 3, WORK );
console.log( A );
console.log( IPIV );
