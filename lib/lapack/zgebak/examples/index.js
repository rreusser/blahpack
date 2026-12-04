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
import zgebal from './../../zgebal/lib/index.js';
import zgebak from './../lib/index.js';

// Balance a 3x3 complex matrix with zgebal, then back-transform its (here: identity) right eigenvectors:
const N = 3;
const A = new Complex128Array( [ 1.0, 1.0, 0.01, 0.0, 0.0, 0.0, 100.0, 0.0, 2.0, -1.0, 0.0, 0.0, 3.0, 0.0, 4.0, 1.0, 5.0, 0.0 ] );
const SCALE = new Float64Array( N );
const ilo = new Int32Array( 1 );
const ihi = new Int32Array( 1 );
zgebal( 'column-major', 'both', N, A, N, ilo, ihi, SCALE, 1 );

// Using the standard interface:
let V = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
zgebak( 'column-major', 'both', 'right', N, ilo[ 0 ], ihi[ 0 ], SCALE, 1, N, V, N );
console.log( reinterpret( V, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
V = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
zgebak.strided( 'both', 'right', N, ilo[ 0 ], ihi[ 0 ], SCALE, 1, 0, N, V, 1, N, 0 );
console.log( reinterpret( V, 0 ) ); // eslint-disable-line no-console
