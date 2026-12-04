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
import zhetrd from './../lib/index.js';

const N = 3;
// 3x3 Hermitian matrix (column-major, interleaved real/imaginary parts):
const Avals = [ 4.0, 0.0, 1.0, 2.0, 3.0, -1.0, 1.0, -2.0, -3.0, 0.0, 2.0, 1.0, 3.0, 1.0, 2.0, -1.0, 5.0, 0.0 ];

// Using the standard interface:
let A = new Complex128Array( Avals );
let d = new Float64Array( N );
let e = new Float64Array( N - 1 );
let TAU = new Complex128Array( N - 1 );
let info = zhetrd( 'column-major', 'upper', N, A, N, d, 1, e, 1, TAU, 1, null );
console.log( info );
console.log( d, e );

// Using the strided interface:
A = new Complex128Array( Avals );
d = new Float64Array( N );
e = new Float64Array( N - 1 );
TAU = new Complex128Array( N - 1 );
info = zhetrd.strided( 'upper', N, A, 1, N, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( N ), 1, 0 );
console.log( info );
console.log( d, e );
