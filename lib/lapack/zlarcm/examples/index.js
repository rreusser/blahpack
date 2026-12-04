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
import zlarcm from './../lib/index.js';

const M = 2;
const N = 2;

// 2x2 real matrix A (column-major):
const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );

// 2x2 complex matrix B (column-major, interleaved re/im):
const B = new Complex128Array( [ 1.0, 1.0, 0.0, 1.0, 2.0, 0.0, 1.0, -1.0 ] );

// Output 2x2 complex matrix C and real workspace:
const C = new Complex128Array( M * N );
const RWORK = new Float64Array( 2 * M * N );

zlarcm( 'column-major', M, N, A, M, B, M, C, M, RWORK );
console.log( C ); // eslint-disable-line no-console
