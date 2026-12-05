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
import zgemqrt from './../lib/index.js';

// Allocate placeholder V (4x3) and T (2x3) compact-WY factors. In practice these come from a prior call to zgeqrt.
const V = new Complex128Array( 12 );
const T = new Complex128Array( 6 );

// Apply Q to a 4x4 identity (yields the unitary factor Q itself when V/T are populated).
const C = new Complex128Array( 16 );
const WORK = new Complex128Array( 4 * 2 );

// zgemqrt.strided( side, trans, M, N, K, nb, V, sV1, sV2, oV, T, sT1, sT2, oT, C, sC1, sC2, oC, WORK, sW, oW )
zgemqrt.strided( 'left', 'no-transpose', 4, 4, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );

console.log( C ); // eslint-disable-line no-console
