/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpttrf from './../../dpttrf/lib/index.js';
import dptcon from './../lib/index.js';

// Symmetric positive definite tridiagonal matrix A = [ 4, 1, 0; 1, 5, 2; 0, 2, 6 ]:
const N = 3;
const d = new Float64Array( [ 4.0, 5.0, 6.0 ] );
const e = new Float64Array( [ 1.0, 2.0 ] );

// One-norm of A (largest absolute column sum):
const anorm = 8.0;

// Factor A = L * D * L^T:
dpttrf( N, d, 1, e, 1 );

const rcond = new Float64Array( 1 );
const WORK = new Float64Array( N );

// Using the standard interface (estimate the reciprocal condition number of A):
let info = dptcon( N, d, 1, e, 1, anorm, rcond, WORK );
console.log( info, rcond[ 0 ] );

// Using the strided interface:
info = dptcon.strided( N, d, 1, 0, e, 1, 0, anorm, rcond, WORK, 1, 0 );
console.log( info, rcond[ 0 ] );
