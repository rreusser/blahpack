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
import zstemr from './../lib/index.js';

// The symmetric tridiagonal matrix with diagonal [ 1, 2, 3, 4 ] and off-diagonal [ 1, 1, 1 ] (e[ N-1 ] is workspace):
const N = 4;
const d = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
const e = new Float64Array( [ 1.0, 1.0, 1.0, 0.0 ] );
const m = new Int32Array( 1 );
const w = new Float64Array( N );
const Z = new Complex128Array( N * N );
const ISUPPZ = new Int32Array( 2 * N );
const tryrac = new Uint8Array( [ 1 ] );

// All eigenvalues and eigenvectors:
const info = zstemr( 'column-major', 'compute-vectors', 'all', N, d, 1, e, 1, 0.0, 0.0, 0, 0, m, w, 1, Z, N, N, ISUPPZ, 1, tryrac, null, null ); // eslint-disable-line max-len

console.log( info ); // eslint-disable-line no-console
console.log( m[ 0 ] ); // eslint-disable-line no-console
console.log( w ); // eslint-disable-line no-console
console.log( new Float64Array( Z.buffer ) ); // eslint-disable-line no-console
console.log( ISUPPZ ); // eslint-disable-line no-console
