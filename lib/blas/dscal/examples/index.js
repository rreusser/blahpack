/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dscal from './../lib/index.js';

const N = 3;

// Using the standard interface (scale x by 2):
let x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
let out = dscal( N, 2.0, x, 1 );
console.log( out );
// => <Float64Array>[ 2.0, -4.0, 6.0 ]

// Using the strided interface:
x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
out = dscal.strided( N, 2.0, x, 1, 0 );
console.log( out );
// => <Float64Array>[ 2.0, -4.0, 6.0 ]
