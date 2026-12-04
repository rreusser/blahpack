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
import zhetrs3 from './../lib/index.js';

// Diagonal Hermitian system. Each column of the storage holds (re, im)

// pairs; the imaginary part of every diagonal entry is zero by definition.
const A = new Complex128Array( [ 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5.0, 0.0 ] );
const e = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
const IPIV = new Int32Array( [ 0, 1 ] );
const B = new Complex128Array( [ 4.0, 0.0, 10.0, 0.0 ] );

zhetrs3( 'column-major', 'lower', 2, 1, A, 2, e, 1, IPIV, 1, B, 2 );
const Bv = reinterpret( B, 0 );
console.log( Bv[ 0 ], Bv[ 2 ] ); // => 1 2
