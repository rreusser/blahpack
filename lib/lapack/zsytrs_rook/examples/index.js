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
import zsytrsRook from './../lib/index.js';

// Solve a complex symmetric 1x1 system: (3+2i)*x = 1+i
const A = new Complex128Array( [ 3.0, 2.0 ] );
const ipiv = new Int32Array( [ 0 ] );
const b = new Complex128Array( [ 1.0, 1.0 ] );

zsytrsRook( 'column-major', 'upper', 1, 1, A, 1, ipiv, 1, b, 1 );
console.log( b ); // eslint-disable-line no-console
