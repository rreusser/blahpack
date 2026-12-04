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
import zgetrf from './../../zgetrf/lib/index.js';
import zla_gerpvgrw from './../lib/index.js';

// 3x3 complex matrix (column-major, interleaved real/imaginary parts):
const N = 3;
const A = new Complex128Array( [
	2.0, 1.0, 1.0, 0.0, 0.0, -1.0,
	0.0, 1.0, 3.0, 0.0, 1.0, 1.0,
	1.0, 0.0, -1.0, 0.0, 4.0, 2.0
] );
const AF = new Complex128Array( A );
const IPIV = new Int32Array( N );

// Factor A = P*L*U:
zgetrf( 'column-major', N, N, AF, N, IPIV, 1 );

// Using the standard interface:
let out = zla_gerpvgrw( 'column-major', N, N, A, N, AF, N );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
out = zla_gerpvgrw.strided( N, N, A, 1, N, 0, AF, 1, N, 0 );
console.log( out ); // eslint-disable-line no-console
