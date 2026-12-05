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
import zsytrf from './../../zsytrf/lib/index.js';
import zla_syrpvgrw from './../lib/index.js';

// 3x3 complex symmetric matrix (column-major, interleaved real/imaginary parts):
const N = 3;
const A = new Complex128Array( [
	2.0, 1.0, 1.0, -1.0, 0.5, 0.0,
	1.0, -1.0, 3.0, 0.0, 0.0, 2.0,
	0.5, 0.0, 0.0, 2.0, 4.0, -1.0
] );
const AF = new Complex128Array( A );
const IPIV = new Int32Array( N );
const WORK = new Float64Array( 2 * N );

// Factor A:
const info = zsytrf( 'column-major', 'upper', N, AF, N, IPIV, 1, null );

// Using the standard interface:
let out = zla_syrpvgrw( 'column-major', 'upper', N, info, A, N, AF, N, IPIV, 1, WORK );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
out = zla_syrpvgrw.strided( 'upper', N, info, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, WORK, 1, 0 );
console.log( out ); // eslint-disable-line no-console
