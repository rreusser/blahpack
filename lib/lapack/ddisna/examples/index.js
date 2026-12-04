/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ddisna from './../lib/index.js';

// Sorted (increasing) eigenvalues of a 4x4 symmetric matrix:
const d = new Float64Array( [ 1.0, 2.0, 4.0, 8.0 ] );
const SEP = new Float64Array( 4 );

// Compute reciprocal condition numbers for the eigenvectors:
const info = ddisna( 'eigenvalues', 4, 4, d, 1, SEP, 1 );
console.log( info );
console.log( SEP );
