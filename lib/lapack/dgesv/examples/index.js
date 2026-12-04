/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesv from './../lib/index.js';

// Solve: A * X = B where A is 3x3 (column-major) and B is 3x1
let A = new Float64Array( [ 2.0, 4.0, 8.0, 1.0, 3.0, 7.0, 1.0, 3.0, 9.0 ] );
let IPIV = new Int32Array( 3 );
let B = new Float64Array( [ 4.0, 10.0, 24.0 ] );

// Using the standard interface:
let info = dgesv( 'column-major', 3, 1, A, 3, IPIV, 1, B, 3 );
console.log( 'info:', info );
// => info: 0
console.log( 'solution X:', B );
// => solution X: Float64Array [ 1.0, 1.0, 1.0 ]

// Using the strided interface:
A = new Float64Array( [ 2.0, 4.0, 8.0, 1.0, 3.0, 7.0, 1.0, 3.0, 9.0 ] );
IPIV = new Int32Array( 3 );
B = new Float64Array( [ 4.0, 10.0, 24.0 ] );
info = dgesv.strided( 3, 1, A, 1, 3, 0, IPIV, 1, 0, B, 1, 3, 0 );
console.log( 'info:', info );
// => info: 0
console.log( 'solution X:', B );
// => solution X: Float64Array [ 1.0, 1.0, 1.0 ]
