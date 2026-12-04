/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgttrf from './../lib/index.js';

// Tridiagonal matrix A (N = 4) with sub-, main and super-diagonals:
const N = 4;
let DL = new Float64Array( [ 1.0, 1.0, 1.0 ] );
let d = new Float64Array( [ 4.0, 4.0, 4.0, 4.0 ] );
let DU = new Float64Array( [ 1.0, 1.0, 1.0 ] );
let DU2 = new Float64Array( N - 2 );
let IPIV = new Int32Array( N );

// Using the standard interface:
let info = dgttrf( N, DL, 1, d, 1, DU, 1, DU2, 1, IPIV, 1 );
console.log( 'info:', info );
console.log( 'd:', d );
console.log( 'IPIV:', IPIV );

// Using the strided interface:
DL = new Float64Array( [ 1.0, 1.0, 1.0 ] );
d = new Float64Array( [ 4.0, 4.0, 4.0, 4.0 ] );
DU = new Float64Array( [ 1.0, 1.0, 1.0 ] );
DU2 = new Float64Array( N - 2 );
IPIV = new Int32Array( N );
info = dgttrf.strided( N, DL, 1, 0, d, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
console.log( 'info:', info );
console.log( 'd:', d );
console.log( 'IPIV:', IPIV );
