/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlatrs from './../lib/index.js';

const N = 3;

// Upper triangular 3-by-3 matrix (row-major):
const A = new Float64Array( [ 4.0, 1.0, 2.0, 0.0, 5.0, 3.0, 0.0, 0.0, 6.0 ] );
const b = [ 1.0, 2.0, 3.0 ];

// Using the standard interface:
let x = new Float64Array( b );
let scale = new Float64Array( 1 );
let CNORM = new Float64Array( N );
let info = dlatrs( 'row-major', 'upper', 'no-transpose', 'non-unit', 'no', N, A, N, x, 1, scale, CNORM, 1 );
console.log( info, x, scale );

// Using the strided interface:
x = new Float64Array( b );
scale = new Float64Array( 1 );
CNORM = new Float64Array( N );
info = dlatrs.strided( 'upper', 'no-transpose', 'non-unit', 'no', N, A, N, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
console.log( info, x, scale );
