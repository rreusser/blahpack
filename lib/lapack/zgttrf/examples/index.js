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
import zgttrf from './../lib/index.js';

// Complex tridiagonal matrix A (N = 4) with sub-, main and super-diagonals:
const N = 4;
let DL = new Complex128Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ] );
let d = new Complex128Array( [ 4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 4.0, 0.0 ] );
let DU = new Complex128Array( [ 1.0, -1.0, 1.0, -1.0, 1.0, -1.0 ] );
let DU2 = new Complex128Array( N - 2 );
let IPIV = new Int32Array( N );

// Using the standard interface:
let info = zgttrf( N, DL, 1, d, 1, DU, 1, DU2, 1, IPIV, 1 );
console.log( 'info:', info );
console.log( 'd:', reinterpret( d, 0 ) );
console.log( 'IPIV:', IPIV );

// Using the strided interface:
DL = new Complex128Array( [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ] );
d = new Complex128Array( [ 4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 4.0, 0.0 ] );
DU = new Complex128Array( [ 1.0, -1.0, 1.0, -1.0, 1.0, -1.0 ] );
DU2 = new Complex128Array( N - 2 );
IPIV = new Int32Array( N );
info = zgttrf.strided( N, DL, 1, 0, d, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
console.log( 'info:', info );
console.log( 'd:', reinterpret( d, 0 ) );
console.log( 'IPIV:', IPIV );
