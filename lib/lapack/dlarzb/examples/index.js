/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarzb from './../lib/index.js';

// Apply a single rowwise reflector from the left to a 2-by-3 matrix C.

//   V is K-by-L = 1-by-2:   [ 0.3, -0.4 ]

//   T is K-by-K = 1-by-1:   [ 0.8 ]

//   C is M-by-N = 2-by-3 (column-major, LDC=2):

//     [ 1.0  3.0  5.0 ]

//     [ 2.0  4.0  6.0 ]

const V = new Float64Array( [ 0.3, -0.4 ] );
const T = new Float64Array( [ 0.8 ] );
const C = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
const WORK = new Float64Array( 3 );

dlarzb( 'column-major', 'left', 'no-transpose', 'backward', 'rowwise', 2, 3, 1, 2, V, 1, T, 1, C, 2, WORK, 3 );
console.log( C ); // eslint-disable-line no-console
