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
import zpttrf from './../../zpttrf/lib/index.js';
import zptcon from './../lib/index.js';

// Hermitian positive definite tridiagonal matrix A = [ 4, 1-i, 0; 1+i, 5, 2i; 0, -2i, 6 ]
// (diagonal `d` and subdiagonal `e`):
const N = 3;
const d = new Float64Array( [ 4.0, 5.0, 6.0 ] );
const e = new Complex128Array( [ 1.0, 1.0, 0.0, -2.0 ] );

// One-norm of A (largest absolute column sum):
const anorm = 7.0 + Math.SQRT2;

// Factor A = L * D * L^H:
zpttrf( N, d, 1, e, 1 );

const rcond = new Float64Array( 1 );
const RWORK = new Float64Array( N );

// Using the standard interface (estimate the reciprocal condition number of A):
let info = zptcon( N, d, 1, e, 1, anorm, rcond, RWORK );
console.log( info, rcond[ 0 ] );

// Using the strided interface:
info = zptcon.strided( N, d, 1, 0, e, 1, 0, anorm, rcond, RWORK, 1, 0 );
console.log( info, rcond[ 0 ] );
