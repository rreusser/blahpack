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
import zpotrf from './../../zpotrf/lib/index.js';
import zpotrs from './../lib/index.js';

// Hermitian positive definite matrix A = [ 4, 1-i, 0; 1+i, 5, 2i; 0, -2i, 6 ] (column-major):
const N = 3;
const data = [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ];

// Right-hand side b = A * [ 1, 1, 1 ]^T:
const rhs = [ 5.0, -1.0, 6.0, 3.0, 6.0, -2.0 ];

// Using the standard interface (factor A = U^H * U, then solve A * X = B):
let A = new Complex128Array( data );
let B = new Complex128Array( rhs );
zpotrf( 'column-major', 'upper', N, A, N );
let info = zpotrs( 'column-major', 'upper', N, 1, A, N, B, N );
console.log( info );
// => 0
console.log( reinterpret( B, 0 ) );
// => <Float64Array>[ ~1, ~0, ~1, ~0, ~1, ~0 ]

// Using the strided interface:
A = new Complex128Array( data );
B = new Complex128Array( rhs );
zpotrf.strided( 'upper', N, A, 1, N, 0 );
info = zpotrs.strided( 'upper', N, 1, A, 1, N, 0, B, 1, N, 0 );
console.log( info );
// => 0
console.log( reinterpret( B, 0 ) );
