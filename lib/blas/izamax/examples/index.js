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
import izamax from './../lib/index.js';

// Index of the element with the largest |Re(x)| + |Im(x)|:
const x = new Complex128Array( [ 1.0, 2.0, 5.0, -1.0, 3.0, 4.0 ] );

// Using the standard interface:
let out = izamax( 3, x, 1 );
console.log( out ); // eslint-disable-line no-console
// => 2

// Using the strided interface (last two elements only):
out = izamax.strided( 2, x, 1, 1 );
console.log( out ); // eslint-disable-line no-console
// => 1
