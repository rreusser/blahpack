/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsyconv from './../lib/index.js';

// A 3x3 symmetric matrix already factorized in place by dsytrf (upper, 1x1 pivots):
const N = 3;
const A = new Float64Array( [ 3.4, 1.0, 1.0, 0.2, 2.5, 1.0, 0.5, 0.5, 2.0 ] );
const IPIV = new Int32Array( [ 0, 1, 2 ] );
const E = new Float64Array( N );

// Using the standard interface (convert the factorization, then revert it):
let info = dsyconv( 'column-major', 'upper', 'convert', N, A, N, IPIV, 1, E, 1 );
console.log( info, A, E );
info = dsyconv( 'column-major', 'upper', 'revert', N, A, N, IPIV, 1, E, 1 );
console.log( info, A );

// Using the strided interface:
info = dsyconv.strided( 'upper', 'convert', N, A, 1, N, 0, IPIV, 1, 0, E, 1, 0 );
console.log( info, A, E );
info = dsyconv.strided( 'upper', 'revert', N, A, 1, N, 0, IPIV, 1, 0, E, 1, 0 );
console.log( info, A );
