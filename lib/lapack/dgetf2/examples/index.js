/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetf2 from './../lib/index.js';

// 3x3 matrix A (column-major):

// [2 1 1]

// [4 3 3]

// [8 7 9]
const A = new Float64Array( [ 2.0, 4.0, 8.0, 1.0, 3.0, 7.0, 1.0, 3.0, 9.0 ] );
const IPIV = new Int32Array( 3 );

const info = dgetf2( 'column-major', 3, 3, A, 3, IPIV, 1 );

console.log( 'info:', info );
console.log( 'A (LU):', A );
console.log( 'IPIV:', IPIV );
