/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import dstemr from './../lib/index.js';

// The 1-2-1 tridiagonal matrix of order 5 (2 on the diagonal, -1 off it):
const N = 5;
const d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0, 2.0 ] );
const e = new Float64Array( [ -1.0, -1.0, -1.0, -1.0, 0.0 ] );

// Outputs: the number of eigenvalues found, the eigenvalues, the eigenvectors and their supports:
const m = new Int32Array( 1 );
const w = new Float64Array( N );
const Z = new Float64Array( N * N );
const ISUPPZ = new Int32Array( 2 * N );
const tryrac = new Uint8Array( [ 1 ] );

// The three largest eigenvalues (0-based indices 2 through 4) and their eigenvectors:
const info = dstemr( 'column-major', 'compute-vectors', 'index', N, d, 1, e, 1, 0.0, 0.0, 2, 4, m, w, 1, Z, N, 3, ISUPPZ, 1, tryrac, null, null ); // eslint-disable-line max-len
console.log( info ); // eslint-disable-line no-console
// => 0
console.log( m[ 0 ] ); // eslint-disable-line no-console
// => 3
console.log( w.slice( 0, m[ 0 ] ) ); // eslint-disable-line no-console
// => <Float64Array>[ ~2.0, ~3.0, ~3.732 ]
