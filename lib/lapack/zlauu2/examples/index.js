/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlauu2 from './../lib/index.js';

const N = 3;

// Upper triangular 3-by-3 complex matrix U (row-major, interleaved re/im):
const U = [ 2.0, 1.0, 1.0, -1.0, 3.0, 0.0, 0.0, 0.0, 4.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 5.0, -1.0 ];

// Using the standard interface (overwrites the upper triangle of A with U*U^H):
let A = new Complex128Array( U );
let out = zlauu2( 'row-major', 'upper', N, A, N );
console.log( out );

// Using the strided interface:
A = new Complex128Array( U );
out = zlauu2.strided( 'upper', N, A, N, 1, 0 );
console.log( out );
