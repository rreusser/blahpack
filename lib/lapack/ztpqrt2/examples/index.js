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
import ztpqrt2 from './../lib/index.js';

// Build a small complex `N`-by-`N` upper triangular `A` and an `M`-by-`N` upper triangular `B` (`L = M = N`):
const M = 3;
const N = 3;
const L = 3;
const A = new Complex128Array([
	2.0,
	0.1,
	0.0,
	0.0,
	0.0,
	0.0,
	0.3,
	-0.2,
	3.0,
	0.4,
	0.0,
	0.0,
	0.1,
	0.3,
	0.2,
	-0.1,
	4.0,
	0.2
]);
const B = new Complex128Array([
	1.1,
	0.5,
	0.0,
	0.0,
	0.0,
	0.0,
	0.4,
	-0.3,
	1.5,
	0.2,
	0.0,
	0.0,
	0.6,
	0.1,
	0.3,
	-0.4,
	1.7,
	0.3
]);
const T = new Complex128Array( N * N );

const info = ztpqrt2( 'column-major', M, N, L, A, N, B, M, T, N );

console.log( 'INFO =', info ); // eslint-disable-line no-console
console.log( 'R    =', A ); // eslint-disable-line no-console
console.log( 'V    =', B ); // eslint-disable-line no-console
console.log( 'T    =', T ); // eslint-disable-line no-console
