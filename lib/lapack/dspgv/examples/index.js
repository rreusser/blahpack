/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dspgv from './../lib/index.js';

const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
const BP = new Float64Array( [ 4.0, 2.0, 5.0, 0.0, 1.0, 3.0 ] );
const W = new Float64Array( 3 );
const Z = new Float64Array( 9 );
const WORK = new Float64Array( 9 );

const info = dspgv( 'column-major', 1, 'compute-vectors', 'upper', 3, AP, BP, W, 1, Z, 3, WORK ); // eslint-disable-line max-len

console.log( 'info:', info );
console.log( 'Eigenvalues (W):', W );
console.log( 'Eigenvectors (Z):', Z );
