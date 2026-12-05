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
import { reinterpret } from '../../../util.js';
import zlapmr from './../lib/index.js';

const N = 3;
const X = new Complex128Array( [ 1.0, 0.1, 2.0, 0.2, 3.0, 0.3, 4.0, 0.4, 5.0, 0.5, 6.0, 0.6, 7.0, 0.7, 8.0, 0.8, 9.0, 0.9 ] );

// Permutation vector (0-based):
const k = new Int32Array( [ 2, 0, 1 ] );

// Using the standard interface:
zlapmr( 'column-major', true, N, N, X, N, k, 1 );
console.log( reinterpret( X, 0 ) );

// Using the strided interface (undo the permutation):
zlapmr.strided( false, N, N, X, 1, N, 0, k, 1, 0 );
console.log( reinterpret( X, 0 ) );
