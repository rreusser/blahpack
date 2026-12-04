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
import zlatrs from './../lib/index.js';

const N = 3;

// Upper triangular 3-by-3 complex matrix (row-major, interleaved re/im):
const A = new Complex128Array( [ 4.0, 1.0, 1.0, -1.0, 2.0, 0.0, 0.0, 0.0, 5.0, 0.0, 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 6.0, -2.0 ] );
const b = [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ];

// Using the standard interface:
let x = new Complex128Array( b );
let scale = new Float64Array( 1 );
let CNORM = new Float64Array( N );
let info = zlatrs( 'row-major', 'upper', 'no-transpose', 'non-unit', 'no', N, A, N, x, 1, scale, CNORM, 1 );
console.log( info, x, scale );

// Using the strided interface:
x = new Complex128Array( b );
scale = new Float64Array( 1 );
CNORM = new Float64Array( N );
info = zlatrs.strided( 'upper', 'no-transpose', 'non-unit', 'no', N, A, N, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
console.log( info, x, scale );
