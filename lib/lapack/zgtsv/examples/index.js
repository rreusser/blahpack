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
import zgtsv from './../lib/index.js';

// Solve A*X = B for a complex tridiagonal matrix A (N = 4); the right-hand side is b = A*[1,2,3,4]:
const N = 4;
const nrhs = 1;
let DL = new Complex128Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ] );
let d = new Complex128Array( [ 4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 4.0, 0.0 ] );
let DU = new Complex128Array( [ 1.0, -1.0, 1.0, -1.0, 1.0, -1.0 ] );
let B = new Complex128Array( [ 6.0, -2.0, 12.0, -2.0, 18.0, -2.0, 19.0, 3.0 ] );

// Using the standard interface:
let info = zgtsv( 'column-major', N, nrhs, DL, 1, d, 1, DU, 1, B, N );
console.log( 'info:', info );
console.log( 'X:', reinterpret( B, 0 ) );

// Using the strided interface:
DL = new Complex128Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ] );
d = new Complex128Array( [ 4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 4.0, 0.0 ] );
DU = new Complex128Array( [ 1.0, -1.0, 1.0, -1.0, 1.0, -1.0 ] );
B = new Complex128Array( [ 6.0, -2.0, 12.0, -2.0, 18.0, -2.0, 19.0, 3.0 ] );
info = zgtsv.strided( N, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, B, 1, N, 0 );
console.log( 'info:', info );
console.log( 'X:', reinterpret( B, 0 ) );
