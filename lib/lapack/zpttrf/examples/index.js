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
import zpttrf from './../lib/index.js';

// Hermitian positive definite tridiagonal matrix A = [ 4, 1-i, 0; 1+i, 5, 2i; 0, -2i, 6 ]
// (diagonal `d` and subdiagonal `e`):
const N = 3;

// Using the standard interface (compute A = L * D * L^H):
let d = new Float64Array( [ 4.0, 5.0, 6.0 ] );
let e = new Complex128Array( [ 1.0, 1.0, 0.0, -2.0 ] );
let info = zpttrf( N, d, 1, e, 1 );
console.log( info, d, reinterpret( e, 0 ) );
// => 0, ...

// Using the strided interface:
d = new Float64Array( [ 4.0, 5.0, 6.0 ] );
e = new Complex128Array( [ 1.0, 1.0, 0.0, -2.0 ] );
info = zpttrf.strided( N, d, 1, 0, e, 1, 0 );
console.log( info, d, reinterpret( e, 0 ) );
