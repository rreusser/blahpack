/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgttrf from './../../dgttrf/lib/index.js';
import dgttrs from './../lib/index.js';

// Tridiagonal matrix A (N = 4); the right-hand side is b = A*[1,2,3,4]:
const N = 4;
const nrhs = 1;
const DL = new Float64Array( [ 1.0, 1.0, 1.0 ] );
const d = new Float64Array( [ 4.0, 4.0, 4.0, 4.0 ] );
const DU = new Float64Array( [ 1.0, 1.0, 1.0 ] );
const DU2 = new Float64Array( N - 2 );
const IPIV = new Int32Array( N );

// Compute the LU factorization of A:
dgttrf( N, DL, 1, d, 1, DU, 1, DU2, 1, IPIV, 1 );

// Using the standard interface:
let B = new Float64Array( [ 6.0, 12.0, 18.0, 19.0 ] );
dgttrs( 'column-major', 'no-transpose', N, nrhs, DL, 1, d, 1, DU, 1, DU2, 1, IPIV, 1, B, N );
console.log( 'X:', B );

// Using the strided interface:
B = new Float64Array( [ 6.0, 12.0, 18.0, 19.0 ] );
dgttrs.strided( 'no-transpose', N, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, N, 0 );
console.log( 'X:', B );
