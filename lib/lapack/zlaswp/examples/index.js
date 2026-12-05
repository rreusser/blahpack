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
import zlaswp from './../lib/index.js';

const N = 3;

// 3-by-3 complex matrix (interleaved re/im):
const A0 = [ 1.0, 1.0, 2.0, 0.0, 3.0, -1.0, 4.0, 2.0, 5.0, 0.0, 6.0, 1.0, 7.0, -2.0, 8.0, 0.0, 9.0, 3.0 ];

// Row interchanges (0-based): swap row 0 with row 2, row 1 with itself, row 2 with itself:
const IPIV = new Int32Array( [ 2, 1, 2 ] );

// Using the standard interface:
let A = new Complex128Array( A0 );
let out = zlaswp( 'row-major', N, A, N, 0, N - 1, IPIV, 1, 1 );
console.log( out );

// Using the strided interface:
A = new Complex128Array( A0 );
out = zlaswp.strided( N, A, N, 1, 0, 0, N - 1, IPIV, 1, 0, 1 );
console.log( out );
