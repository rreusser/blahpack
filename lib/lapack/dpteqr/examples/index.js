/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpteqr from './../lib/index.js';

// 4x4 SPD tridiagonal matrix:

// [ 4  1  0  0 ]

// [ 1  4  1  0 ]

// [ 0  1  4  1 ]

// [ 0  0  1  4 ]

const d = new Float64Array( [ 4.0, 4.0, 4.0, 4.0 ] );
const e = new Float64Array( [ 1.0, 1.0, 1.0 ] );
const N = 4;

// Compute eigenvalues and eigenvectors:
const info = dpteqr( 'column-major', 'initialize', N, d, 1, e, 1, new Float64Array( N * N ), N, new Float64Array( 4 * N ) ); // eslint-disable-line max-len

console.log( 'info:', info );
console.log( 'eigenvalues:', d );
