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
import zgttrf from './../../zgttrf/lib/index.js';
import zgttrs from './../lib/index.js';

// Complex tridiagonal matrix A (N = 4); the right-hand side is b = A*[1,2,3,4]:
const N = 4;
const nrhs = 1;
const DL = new Complex128Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ] );
const d = new Complex128Array( [ 4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 4.0, 0.0 ] );
const DU = new Complex128Array( [ 1.0, -1.0, 1.0, -1.0, 1.0, -1.0 ] );
const DU2 = new Complex128Array( N - 2 );
const IPIV = new Int32Array( N );

// Compute the LU factorization of A:
zgttrf( N, DL, 1, d, 1, DU, 1, DU2, 1, IPIV, 1 );

// Using the standard interface:
let B = new Complex128Array( [ 6.0, -2.0, 12.0, -2.0, 18.0, -2.0, 19.0, 3.0 ] );
zgttrs( 'column-major', 'no-transpose', N, nrhs, DL, 1, d, 1, DU, 1, DU2, 1, IPIV, 1, B, N );
console.log( 'X:', reinterpret( B, 0 ) );

// Using the strided interface:
B = new Complex128Array( [ 6.0, -2.0, 12.0, -2.0, 18.0, -2.0, 19.0, 3.0 ] );
zgttrs.strided( 'no-transpose', N, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, N, 0 );
console.log( 'X:', reinterpret( B, 0 ) );
