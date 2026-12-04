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
import { reinterpret } from '../../../util.js';
import zsptrs from './../lib/index.js';

// Solve a 2x2 symmetric system A*x = b using pre-factored packed storage.

// Factored upper-triangle AP for a 2x2 symmetric matrix with trivial pivoting:
const AP = new Complex128Array( [ 4.0, 1.0, 1.0, 2.0, 5.0, -1.0 ] );
const IPIV = new Int32Array( [ 0, 1 ] );
const B = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0 ] );

const info = zsptrs.strided( 'upper', 2, 1, AP, 1, 0, IPIV, 1, 0, B, 1, 2, 0 );
const Bv = reinterpret( B, 0 );

console.log( 'info = %d', info );
console.log( 'Solution: [(%f, %f), (%f, %f)]', Bv[ 0 ], Bv[ 1 ], Bv[ 2 ], Bv[ 3 ] );
