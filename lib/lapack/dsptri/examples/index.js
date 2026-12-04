/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsptrf from './../../dsptrf/lib/index.js';
import dsptri from './../lib/index.js';

// 3x3 symmetric positive definite matrix (lower packed):

// [4 2 1]

// [2 5 3]

// [1 3 6]
const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
const IPIV = new Int32Array( 3 );
const WORK = new Float64Array( 3 );

// Factor A = L * D * L^T...
let info = dsptrf( 'column-major', 'lower', 3, AP, IPIV, 1 );

console.log( 'dsptrf info:', info );

// Compute the inverse of A...
info = dsptri.strided( 'lower', 3, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );

console.log( 'dsptri info:', info );
console.log( 'inv(A) (lower packed):', AP );
