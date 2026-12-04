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
import zpbtrf from './../../zpbtrf/lib/index.js';
import zpbtrs from './../lib/index.js';

// Hermitian positive definite tridiagonal matrix A = [ 4, 1-i, 0; 1+i, 5, 2i; 0, -2i, 6 ]
// stored in upper band format (kd = 1, LDAB = 2, column-major):
const N = 3;
const kd = 1;
const LDAB = kd + 1;
const data = [ 0.0, 0.0, 4.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, 2.0, 6.0, 0.0 ];

// Right-hand side b = A * [ 1, 1, 1 ]^T:
const rhs = [ 5.0, -1.0, 6.0, 3.0, 6.0, -2.0 ];

// Using the standard interface (factor A = U^H * U, then solve A * X = B):
let AB = new Complex128Array( data );
let B = new Complex128Array( rhs );
zpbtrf( 'column-major', 'upper', N, kd, AB, LDAB );
let info = zpbtrs( 'column-major', 'upper', N, kd, 1, AB, LDAB, B, N );
console.log( info );
// => 0
console.log( reinterpret( B, 0 ) );
// => <Float64Array>[ ~1, ~0, ~1, ~0, ~1, ~0 ]

// Using the strided interface:
AB = new Complex128Array( data );
B = new Complex128Array( rhs );
zpbtrf.strided( 'upper', N, kd, AB, 1, LDAB, 0 );
info = zpbtrs.strided( 'upper', N, kd, 1, AB, 1, LDAB, 0, B, 1, N, 0 );
console.log( info );
// => 0
console.log( reinterpret( B, 0 ) );
