/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlapmt from './../lib/index.js';

const N = 3;
const X = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0 ] );

// Permutation vector (0-based):
const k = new Int32Array( [ 2, 0, 1 ] );

// Using the standard interface:
dlapmt( 'column-major', true, N, N, X, N, k, 1 );
console.log( X );

// Using the strided interface (undo the permutation):
dlapmt.strided( false, N, N, X, 1, N, 0, k, 1, 0 );
console.log( X );
