/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrs3 from './../lib/index.js';

// 2x2 diagonal system. The matrix is its own factorization with 1x1 pivots,

// So the off-diagonal of D (e) is zero and IPIV is [ 0, 1 ].
const A = new Float64Array( [ 4.0, 0.0, 0.0, 5.0 ] );
const e = new Float64Array( [ 0.0, 0.0 ] );
const IPIV = new Int32Array( [ 0, 1 ] );
const B = new Float64Array( [ 4.0, 10.0 ] );

dsytrs3( 'column-major', 'lower', 2, 1, A, 2, e, 1, IPIV, 1, B, 2 );
console.log( B ); // => Float64Array [ 1, 2 ]
