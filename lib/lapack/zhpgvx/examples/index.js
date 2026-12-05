/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zhpgvx from './../lib/index.js';

// A = [4 1-i; 1+i 5] in upper packed storage (complex interleaved):
const m = new Int32Array( 1 );

const AP = new Complex128Array( [ 4, 0, 1, -1, 5, 0 ] );

// B = [2 0; 0 3] in upper packed storage:
const BP = new Complex128Array( [ 2, 0, 0, 0, 3, 0 ] );

const W = new Float64Array( 2 );
const Z = new Complex128Array( 4 );
const WORK = new Complex128Array( 10 );
const RWORK = new Float64Array( 20 );
const IWORK = new Int32Array( 15 );
const IFAIL = new Int32Array( 2 );

const info = zhpgvx( 'column-major', 1, 'compute-vectors', 'all', 'upper', 2, AP, BP, 0, 0, 0, 0, 0, m, W, 1, Z, 2, WORK, RWORK, IWORK, IFAIL, 1 ); // eslint-disable-line max-len

console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'M (eigenvalues found):', m[ 0 ] ); // eslint-disable-line no-console
console.log( 'Eigenvalues (W):', W ); // eslint-disable-line no-console
console.log( 'Eigenvectors (Z):', Z ); // eslint-disable-line no-console
