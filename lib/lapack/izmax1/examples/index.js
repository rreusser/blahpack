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
import izmax1 from './../lib/index.js';

// Index of the element with the largest modulus |x|:
const x = new Complex128Array( [ 1.0, 2.0, 3.0, -4.0, 5.0, 1.0 ] );

// Using the standard interface:
let out = izmax1( 3, x, 1 );
console.log( out ); // eslint-disable-line no-console
// => 2

// Using the strided interface (last two elements only):
out = izmax1.strided( 2, x, 1, 1 );
console.log( out ); // eslint-disable-line no-console
// => 1
