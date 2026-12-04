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
import { reinterpret } from '../../../util.js';
import zhetf2 from './../lib/index.js';

const N = 3;
// 3x3 Hermitian matrix (column-major, interleaved real/imaginary parts):
const Avals = [ 4.0, 0.0, 1.0, 2.0, 3.0, -1.0, 1.0, -2.0, -3.0, 0.0, 2.0, 1.0, 3.0, 1.0, 2.0, -1.0, 5.0, 0.0 ];

// Using the standard interface:
let A = new Complex128Array( Avals );
let IPIV = new Int32Array( N );
let info = zhetf2( 'column-major', 'upper', N, A, N, IPIV, 1 );
console.log( info, IPIV );
console.log( reinterpret( A, 0 ) );

// Using the strided interface:
A = new Complex128Array( Avals );
IPIV = new Int32Array( N );
info = zhetf2.strided( 'upper', N, A, 1, N, 0, IPIV, 1, 0 );
console.log( info, IPIV );
console.log( reinterpret( A, 0 ) );
