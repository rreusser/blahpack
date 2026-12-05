/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import dznrm2 from './../lib/index.js';

// Euclidean norm of a complex vector:
const x = new Complex128Array( [ 3.0, 4.0, -6.0, 8.0, 0.0, 0.0 ] );

// Using the standard interface:
let out = dznrm2( 3, x, 1 );
console.log( out ); // eslint-disable-line no-console
// => ~11.180

// Using the strided interface (last two elements only):
out = dznrm2.strided( 2, x, 1, 1 );
console.log( out ); // eslint-disable-line no-console
// => 10.0
