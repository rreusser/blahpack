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
import ztplqt2 from './../lib/index.js';

// 2x2 complex lower-triangular A and 2x2 complex pentagonal B (l=2).
const A = new Complex128Array( [ 2.0, 0.3, 0.5, -0.2, 0.0, 0.0, 3.0, 0.4 ] );
const B = new Complex128Array( [ 1.0, 0.2, 0.3, 0.4, 0.5, -0.1, 1.1, -0.3 ] );
const T = new Complex128Array( 4 );

const info = ztplqt2( 'column-major', 2, 2, 2, A, 2, B, 2, T, 2 );
console.log( info ); // eslint-disable-line no-console
