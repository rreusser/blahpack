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
import ztrttf from './../lib/index.js';

const N = 3;

// Column-major entries of a 3-by-3 upper triangular complex matrix:
const A = new Complex128Array( [
	2.0, 1.0, 0.0, 0.0, 0.0, 0.0,
	1.0, -1.0, 3.0, 0.0, 0.0, 0.0,
	0.0, 2.0, 1.0, 1.0, 4.0, -1.0
] );

// Rectangular full packed storage holds N*(N+1)/2 elements:
const ARF = new Complex128Array( ( N * ( N + 1 ) ) / 2 );

// Using the standard interface:
let info = ztrttf( 'column-major', 'no-transpose', 'upper', N, A, N, ARF, 1 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( ARF, 0 ) ); // eslint-disable-line no-console

// Using the strided interface, in conjugate-transposed RFP format:
info = ztrttf.strided( 'conjugate-transpose', 'upper', N, A, 1, N, 0, ARF, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( ARF, 0 ) ); // eslint-disable-line no-console
