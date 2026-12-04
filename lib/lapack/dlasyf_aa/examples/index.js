/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasyfAa from './../lib/index.js';

// Symmetric 3x3 matrix (column-major lower triangle):
const A = new Float64Array( [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.5, 2.0, 1.5, 6.0 ] );
const H = new Float64Array( 9 );
const WORK = new Float64Array( 3 );
const IPIV = new Int32Array( 3 );

dlasyfAa( 'column-major', 'lower', 1, 3, 3, A, 3, IPIV, 1, H, 3, WORK );
console.log( A );
console.log( IPIV );
