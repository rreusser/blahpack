/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dspgvx from './../lib/index.js';

// A = [4 2 1; 2 5 3; 1 3 6] in upper packed storage:
const m = new Int32Array( 1 );

const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );

// B = [4 2 0; 2 5 1; 0 1 3] in upper packed storage:
const BP = new Float64Array( [ 4.0, 2.0, 5.0, 0.0, 1.0, 3.0 ] );

const W = new Float64Array( 3 );
const Z = new Float64Array( 9 );
const WORK = new Float64Array( 24 );
const IWORK = new Int32Array( 15 );
const IFAIL = new Int32Array( 3 );

const info = dspgvx( 'column-major', 1, 'compute-vectors', 'all', 'upper', 3, AP, BP, 0, 0, 0, 0, 0, m, W, 1, Z, 3, WORK, IWORK, IFAIL, 1 ); // eslint-disable-line max-len

console.log( 'info:', info );
console.log( 'M (eigenvalues found):', m[ 0 ] );
console.log( 'Eigenvalues (W):', W );
console.log( 'Eigenvectors (Z):', Z );
