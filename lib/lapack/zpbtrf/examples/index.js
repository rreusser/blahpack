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
import zpbtrf from './../lib/index.js';

// Hermitian positive definite tridiagonal matrix A = [ 4, 1-i, 0; 1+i, 5, 2i; 0, -2i, 6 ]
// stored in upper band format (kd = 1, LDAB = 2, column-major):
const N = 3;
const kd = 1;
const LDAB = kd + 1;
const data = [ 0.0, 0.0, 4.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, 2.0, 6.0, 0.0 ];

// Using the standard interface (compute the Cholesky factor U such that A = U^H * U):
let AB = new Complex128Array( data );
let info = zpbtrf( 'column-major', 'upper', N, kd, AB, LDAB );
console.log( info );
// => 0
console.log( reinterpret( AB, 0 ) );

// Using the strided interface:
AB = new Complex128Array( data );
info = zpbtrf.strided( 'upper', N, kd, AB, 1, LDAB, 0 );
console.log( info );
// => 0
console.log( reinterpret( AB, 0 ) );
