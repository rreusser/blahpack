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
import zpotrf from './../../zpotrf/lib/index.js';
import zla_porpvgrw from './../lib/index.js';

// 3x3 Hermitian positive definite matrix (column-major, interleaved real/imaginary parts):
const N = 3;
const A = new Complex128Array( [
	4.0, 0.0, 1.0, -1.0, 0.5, 0.0,
	1.0, 1.0, 5.0, 0.0, 0.0, -2.0,
	0.5, 0.0, 0.0, 2.0, 6.0, 0.0
] );
const AF = new Complex128Array( A );
const WORK = new Float64Array( 2 * N );

// Cholesky factorization A = U^H*U:
zpotrf( 'column-major', 'upper', N, AF, N );

// Using the standard interface:
let out = zla_porpvgrw( 'column-major', 'upper', N, A, N, AF, N, WORK );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
out = zla_porpvgrw.strided( 'upper', N, A, 1, N, 0, AF, 1, N, 0, WORK, 1, 0 );
console.log( out ); // eslint-disable-line no-console
