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
import { reinterpret } from '../../../util.js';
import zhetrf from './../../zhetrf/lib/index.js';
import zhetrs2 from './../lib/index.js';

const N = 3;
const nrhs = 1;
// 3x3 Hermitian matrix (column-major, interleaved real/imaginary parts):
const Avals = [ 4.0, 0.0, 1.0, 2.0, 3.0, -1.0, 1.0, -2.0, -3.0, 0.0, 2.0, 1.0, 3.0, 1.0, 2.0, -1.0, 5.0, 0.0 ];
// Right-hand side (3x1):
const Bvals = [ 1.0, 0.0, 2.0, 1.0, -1.0, 3.0 ];

// Factor A = U*D*U^H:
const A = new Complex128Array( Avals );
const IPIV = new Int32Array( N );
zhetrf( 'column-major', 'upper', N, A, N, IPIV, 1, null );
const WORK = new Complex128Array( N );

// Using the standard interface:
let B = new Complex128Array( Bvals );
let info = zhetrs2( 'column-major', 'upper', N, nrhs, A, N, IPIV, 1, B, N, WORK );
console.log( info );
console.log( reinterpret( B, 0 ) );

// Using the strided interface:
B = new Complex128Array( Bvals );
info = zhetrs2.strided( 'upper', N, nrhs, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, WORK, 1, 0 );
console.log( info );
console.log( reinterpret( B, 0 ) );
