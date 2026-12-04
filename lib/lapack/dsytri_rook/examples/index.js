/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytriRook from './../lib/index.js';

// 3x3 symmetric positive definite matrix already factored by dsytrf_rook

// (column-major). The diagonal of D and the multipliers from the

// Factorization are stored in A.
const A = new Float64Array( [ 4.0, 0.5, 0.25, 0.0, 4.0, 0.6875, 0.0, 0.0, 4.40625 ] );
const IPIV = new Int32Array( [ 0, 1, 2 ] );
const WORK = new Float64Array( 3 );

const info = dsytriRook( 'column-major', 'upper', 3, A, 3, IPIV, 1, WORK );

console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'A (inverse):', A ); // eslint-disable-line no-console
