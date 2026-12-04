/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsbgv from './../lib/index.js';

// 3x3 diagonal matrices (KA=KB=0), A = diag(5, 6, 7), B = diag(2, 3, 4):
const AB = new Float64Array( [ 5.0, 6.0, 7.0 ] );
const BB = new Float64Array( [ 2.0, 3.0, 4.0 ] );
const W = new Float64Array( 3 );
const Z = new Float64Array( 9 );
const WORK = new Float64Array( 9 );

const info = dsbgv( 'column-major', 'compute-vectors', 'upper', 3, 0, 0, AB, 1, BB, 1, W, 1, Z, 3, WORK ); // eslint-disable-line max-len

console.log( 'info:', info );
console.log( 'Eigenvalues (W):', W );
console.log( 'Eigenvectors (Z):', Z );
