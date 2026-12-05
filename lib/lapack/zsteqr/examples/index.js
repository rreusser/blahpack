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
import zsteqr from './../lib/index.js';

// Symmetric tridiagonal matrix with diagonal `d` and subdiagonal `e`:
const N = 3;
let d = new Float64Array( [ 4.0, 4.0, 4.0 ] );
let e = new Float64Array( [ 1.0, 1.0 ] );
let Z = new Complex128Array( N * N );
const WORK = new Float64Array( 2 * ( N - 1 ) );

// Using the standard interface:
let info = zsteqr( 'column-major', 'initialize', N, d, 1, e, 1, Z, N, WORK );
console.log( info, d, Z );

// Using the strided interface:
d = new Float64Array( [ 4.0, 4.0, 4.0 ] );
e = new Float64Array( [ 1.0, 1.0 ] );
Z = new Complex128Array( N * N );
info = zsteqr.strided( 'initialize', N, d, 1, 0, e, 1, 0, Z, 1, N, 0, WORK, 1, 0 );
console.log( info, d, Z );
