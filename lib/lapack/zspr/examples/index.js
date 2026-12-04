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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zspr from './../lib/index.js';

const N = 3;
const alpha = new Complex128( 1.0, 0.0 );
const x = new Complex128Array( [ 1.0, 2.0, -3.0, 0.5, 2.0, -1.0 ] );

// Packed upper triangle of a 3x3 symmetric matrix (N*(N+1)/2 complex elements):
let AP = new Complex128Array( N * ( N + 1 ) / 2 );

// Using the standard interface:
let out = zspr( 'column-major', 'upper', N, alpha, x, 1, AP );
console.log( out );

// Using the strided interface:
AP = new Complex128Array( N * ( N + 1 ) / 2 );
out = zspr.strided( 'upper', N, alpha, x, 1, 0, AP, 1, 0 );
console.log( out );
