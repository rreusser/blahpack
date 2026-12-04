/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqz2 from './../lib/index.js';

// Set up a 5x5 upper-Hessenberg `A` and upper-triangular `B` with a 2x2 bulge at rows 1..2, cols 0..1 (column-major layout):
const N = 5;
const A = new Float64Array([
	1.2, 0.9, 0.4, 0.0, 0.0,
	0.8, 1.5, 0.3, 0.7, 0.0,
	0.5, 0.6, 1.8, 0.9, 0.4,
	0.2, 0.3, 0.7, 2.0, 0.5,
	0.1, 0.2, 0.4, 0.6, 2.2
]);
const B = new Float64Array([
	2.1, 0.5, 0.7, 0.0, 0.0,
	0.0, 2.3, 0.4, 0.0, 0.0,
	0.0, 0.0, 2.5, 0.3, 0.0,
	0.0, 0.0, 0.0, 2.7, 0.2,
	0.0, 0.0, 0.0, 0.0, 2.9
]);
const Q = new Float64Array([ 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1 ]);
const Z = new Float64Array([ 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1 ]);

dlaqz2( 'column-major', true, true, 0, 0, N - 1, N - 1, A, N, B, N, N, 0, Q, N, N, 0, Z, N );

console.log( A ); // eslint-disable-line no-console
console.log( B ); // eslint-disable-line no-console
