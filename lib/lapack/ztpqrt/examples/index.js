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
import { reinterpret } from '../../../util.js';
import ztpqrt from './../lib/index.js';

// Upper triangular N-by-N matrix A (column-major, complex):
const A = new Complex128Array( 16 );

// Pentagonal M-by-N matrix B with l=2 upper-trapezoidal trailing rows (column-major, complex):
const B = new Complex128Array( 16 );

// Block reflector storage T: rows = nb, columns = N (concatenation of per-panel nb-by-ib blocks)
const nb = 2;
const T = new Complex128Array( nb * 4 );

// Workspace: at least nb*N complex elements
const WORK = new Complex128Array( nb * 4 );


reinterpret( A, 0 ).set([
	2.0,
	0.1,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	0.0,
	0.5,
	0.0,
	3.0,
	-0.2,
	0.0,
	0.0,
	0.0,
	0.0,
	0.25,
	-0.1,
	0.75,
	0.0,
	4.0,
	0.3,
	0.0,
	0.0,
	0.1,
	0.0,
	0.2,
	0.1,
	0.3,
	-0.1,
	5.0,
	0.0
]);

reinterpret( B, 0 ).set([
	1.0,
	0.3,
	0.3,
	-0.1,
	0.7,
	0.2,
	0.0,
	0.0,
	0.5,
	0.2,
	1.1,
	0.0,
	0.4,
	0.0,
	1.3,
	0.2,
	0.25,
	-0.1,
	0.6,
	0.1,
	1.2,
	0.3,
	0.5,
	-0.3,
	0.1,
	0.0,
	0.2,
	-0.1,
	0.9,
	-0.2,
	0.6,
	0.1
]);

const info = ztpqrt( 'column-major', 4, 4, 2, nb, A, 4, B, 4, T, nb, WORK );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
