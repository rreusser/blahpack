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
import zgeqrt from './../lib/index.js';

// Column-major 4x3 complex matrix.
const A = new Complex128Array( 12 );
const Av = reinterpret( A, 0 );
const src = [ 2.0, 0.5, 1.0, -0.3, 3.0, 0.2, 1.0, -0.4, 1.0, -0.2, 4.0, 0.4, 2.0, 0.1, 3.0, -0.2, 3.0, 0.1, 2.0, -0.1, 5.0, 0.3, 1.0, 0.5 ]; // eslint-disable-line max-len
const T = new Complex128Array( 6 ); // T is nb-by-min(M,N) = 2-by-3
const WORK = new Complex128Array( 12 ); // workspace of length >= nb*N
let info, i;
for ( i = 0; i < src.length; i++ ) {
	Av[ i ] = src[ i ];
}

// Using the standard interface (column-major):
info = zgeqrt( 'column-major', 4, 3, 2, A, 4, T, 2, WORK );
console.log( info );

// Using the strided interface:
info = zgeqrt.strided( 4, 3, 2, A, 1, 4, 0, T, 1, 2, 0, WORK, 1, 0 );
console.log( info );
