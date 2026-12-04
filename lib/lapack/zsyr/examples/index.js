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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zsyr from './../lib/index.js';

// Complex symmetric 3x3 matrix (column-major):
const N = 3;
const dataA = [ 4.0, 1.0, 1.0, 0.0, 2.0, -1.0, 1.0, 0.0, 3.0, 0.5, 0.5, 0.0, 2.0, -1.0, 0.5, 0.0, 5.0, 2.0 ];
let A = new Complex128Array( dataA );
const x = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0, -1.0, 2.0 ] );
const alpha = new Complex128( 1.0, 0.0 );

// Using the standard interface (A = alpha*x*x^T + A):
let out = zsyr( 'column-major', 'upper', N, alpha, x, 1, A, N );
console.log( out );

// Using the strided interface:
A = new Complex128Array( dataA );
out = zsyr.strided( 'upper', N, alpha, x, 1, 0, A, 1, N, 0 );
console.log( out );
