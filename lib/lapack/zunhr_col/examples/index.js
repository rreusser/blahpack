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
import zunhrCol from './../lib/index.js';

// 3x3 identity matrix Q_in (orthonormal columns), stored as Complex128 entries:
const M = 3;
const N = 3;
const nb = 1;
const A = new Complex128Array( M * N );
const view = reinterpret( A, 0 );
view[ 0 ] = 1.0; // (0,0)
view[ 2 * ( 1 + M ) ] = 1.0; // (1,1)
view[ 2 * ( 2 + ( 2 * M ) ) ] = 1.0; // (2,2)
const T = new Complex128Array( M * N );
const d = new Complex128Array( N );

// Reconstruct the Householder vectors V (in A), block reflectors T, and sign vector d:
const info = zunhrCol( 'column-major', M, N, nb, A, M, T, M, d, 1 );
console.log( info );
console.log( d );
