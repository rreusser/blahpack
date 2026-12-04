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
import zhsein from './../lib/index.js';

// Upper-triangular complex Hessenberg H (2-by-2, column-major) with eigenvalues 1 and 2:
const N = 2;
const H = new Complex128Array([ 1.0, 0.0, 0.0, 0.0, 0.5, 0.0, 2.0, 0.0 ]);

// Known eigenvalues (the diagonal of H):
const w = new Complex128Array([ 1.0, 0.0, 2.0, 0.0 ]);

// Compute the right eigenvector for every eigenvalue:
const SELECT = new Uint8Array([ 1, 1 ]);
const VL = new Complex128Array( N * N );
const VR = new Complex128Array( N * N );
const WORK = new Complex128Array( N * N );
const RWORK = new Float64Array( N );
const IFAILL = new Int32Array( N );
const IFAILR = new Int32Array( N );

// On exit, `m[ 0 ]` holds the number of computed eigenvectors:
const m = new Int32Array( 1 );

const out = zhsein( 'column-major', 'right', 'no-source', 'no-init', SELECT, 1, N, H, N, w, 1, VL, N, VR, N, N, m, WORK, RWORK, IFAILL, 1, IFAILR, 1 );

console.log( 'info: %d, m: %d', out, m[ 0 ] ); // eslint-disable-line no-console
