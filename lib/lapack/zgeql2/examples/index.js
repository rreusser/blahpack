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
import zgeql2 from './../lib/index.js';

// 3x2 complex matrix in column-major order. Pairs are (re, im):
const M = 3;
const N = 2;
const A = new Complex128Array( [ 1, 0, 2, 0, 3, 0, 4, 1, 5, 1, 6, 1 ] );
const TAU = new Complex128Array( N );
const WORK = new Complex128Array( N );

// Compute the QL factorization (column-major):
const info = zgeql2( 'column-major', M, N, A, M, TAU, 1, WORK );
console.log( info );
console.log( reinterpret( A, 0 ) );
console.log( reinterpret( TAU, 0 ) );
