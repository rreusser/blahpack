/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasy2 from './../lib/index.js';

// Solve TL*X + X*TR = scale*B for 2-by-2 TL, TR and B (column-major):
const N = 2;
const TL = new Float64Array( [ 4.0, 1.0, 2.0, 3.0 ] );
const TR = new Float64Array( [ 2.0, 0.0, 1.0, 5.0 ] );
const B = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );

// Using the standard interface:
let X = new Float64Array( N * N );
let scale = new Float64Array( 1 );
let xnorm = new Float64Array( 1 );
let info = dlasy2( 'column-major', false, false, 1, N, N, TL, N, TR, N, B, N, scale, X, N, xnorm );
console.log( info, X, scale, xnorm );

// Using the strided interface:
X = new Float64Array( N * N );
scale = new Float64Array( 1 );
xnorm = new Float64Array( 1 );
info = dlasy2.strided( false, false, 1, N, N, TL, 1, N, 0, TR, 1, N, 0, B, 1, N, 0, scale, X, 1, N, 0, xnorm );
console.log( info, X, scale, xnorm );
