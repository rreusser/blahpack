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
import zhbtrd from './../lib/index.js';

// 4x4 Hermitian tridiagonal (KD=1), upper band storage (LDAB=2):

const AB = new Complex128Array( 8 );
AB.set( [ 4, 0 ], 1 );
AB.set( [ 1, 1 ], 2 );
AB.set( [ 5, 0 ], 3 );
AB.set( [ 2, -1 ], 4 );
AB.set( [ 6, 0 ], 5 );
AB.set( [ 3, 1 ], 6 );
AB.set( [ 7, 0 ], 7 );
const d = new Float64Array( 4 );
const e = new Float64Array( 3 );
const Q = new Complex128Array( 16 );
const WORK = new Complex128Array( 4 );

zhbtrd( 'column-major', 'initialize', 'upper', 4, 1, AB, 2, d, 1, e, 1, Q, 4, WORK );

console.log( 'Diagonal (d):', d ); // eslint-disable-line no-console
console.log( 'Off-diagonal (e):', e ); // eslint-disable-line no-console
