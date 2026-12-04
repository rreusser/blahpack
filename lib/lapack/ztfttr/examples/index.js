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
import ztfttr from './../lib/index.js';

const N = 3;

// Triangular matrix in Rectangular Full Packed (RFP) format, N*(N+1)/2 complex elements:
const ARF = new Complex128Array( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0, 4.0, 0.0, 5.0, 2.0, 6.0, 0.0 ] );

// Using the standard interface:
let A = new Complex128Array( N * N );
ztfttr( 'row-major', 'no-transpose', 'upper', N, ARF, 1, A, N );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( N * N );
ztfttr.strided( 'no-transpose', 'upper', N, ARF, 1, 0, A, N, 1, 0 );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
