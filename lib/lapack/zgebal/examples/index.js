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
import zgebal from './../lib/index.js';

// Balance a badly scaled 3x3 complex matrix (column-major):
const N = 3;
const ilo = new Int32Array( 1 );
const ihi = new Int32Array( 1 );

// Using the standard interface:
let A = new Complex128Array( [ 1.0, 1.0, 0.01, 0.0, 0.0, 0.0, 100.0, 0.0, 2.0, -1.0, 0.0, 0.0, 3.0, 0.0, 4.0, 1.0, 5.0, 0.0 ] );
let SCALE = new Float64Array( N );
let info = zgebal( 'column-major', 'both', N, A, N, ilo, ihi, SCALE, 1 );
console.log( info, ilo[ 0 ], ihi[ 0 ], SCALE, reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( [ 1.0, 1.0, 0.01, 0.0, 0.0, 0.0, 100.0, 0.0, 2.0, -1.0, 0.0, 0.0, 3.0, 0.0, 4.0, 1.0, 5.0, 0.0 ] );
SCALE = new Float64Array( N );
info = zgebal.strided( 'both', N, A, 1, N, 0, ilo, ihi, SCALE, 1, 0 );
console.log( info, ilo[ 0 ], ihi[ 0 ], SCALE, reinterpret( A, 0 ) ); // eslint-disable-line no-console
