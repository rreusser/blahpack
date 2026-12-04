/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dspevx from './../lib/index.js';

// 3x3 symmetric [[2,1,0],[1,3,1],[0,1,4]] upper packed:
const m = new Int32Array( 1 );

const AP = new Float64Array( [ 2.0, 1.0, 3.0, 0.0, 1.0, 4.0 ] );
const w = new Float64Array( 3 );
const Z = new Float64Array( 9 );
const WORK = new Float64Array( 24 );
const IWORK = new Int32Array( 15 );
const IFAIL = new Int32Array( 3 );

dspevx.strided( 'compute-vectors', 'all', 'upper', 3, AP, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 3, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len

console.log( 'Number of eigenvalues found: %d', m[ 0 ] );
console.log( 'Eigenvalues:', w );
console.log( 'Eigenvectors (column-major):', Z );
