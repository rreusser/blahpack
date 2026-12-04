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
import { reinterpret } from '../../../util.js';
import zpotrf from './../../zpotrf/lib/index.js';
import zpotri from './../lib/index.js';

// Hermitian positive definite matrix A = [ 4, 1-i, 0; 1+i, 5, 2i; 0, -2i, 6 ] (column-major):
const N = 3;
const data = [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ];

// Using the standard interface (factor A = U^H * U, then compute inv(A) from U):
let A = new Complex128Array( data );
zpotrf( 'column-major', 'upper', N, A, N );
let info = zpotri( 'column-major', 'upper', N, A, N );
console.log( info );
// => 0
console.log( reinterpret( A, 0 ) );

// Using the strided interface:
A = new Complex128Array( data );
zpotrf.strided( 'upper', N, A, 1, N, 0 );
info = zpotri.strided( 'upper', N, A, 1, N, 0 );
console.log( info );
// => 0
console.log( reinterpret( A, 0 ) );
