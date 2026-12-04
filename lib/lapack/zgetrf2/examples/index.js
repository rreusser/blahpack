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
import zgetrf2 from './../lib/index.js';

const N = 3;

// Column-major, nonsingular 3-by-3 complex matrix (interleaved re/im):
const A0 = [ 4.0, 1.0, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 5.0, 2.0, 1.0, 1.0, 2.0, 1.0, 1.0, -1.0, 6.0, 0.0 ];

// Using the standard interface:
let A = new Complex128Array( A0 );
let IPIV = new Int32Array( N );
let out = zgetrf2( 'column-major', N, N, A, N, IPIV, 1 );
console.log( out, IPIV ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( A0 );
IPIV = new Int32Array( N );
out = zgetrf2.strided( N, N, A, 1, N, 0, IPIV, 1, 0 );
console.log( out, IPIV ); // eslint-disable-line no-console
