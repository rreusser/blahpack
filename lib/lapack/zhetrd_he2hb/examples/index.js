/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable camelcase, no-console */

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetrd_he2hb from './../lib/index.js';

const N = 6;
const kd = 2;
const A = new Complex128Array( N * N );
const ar = reinterpret( A, 0 );
const AB = new Complex128Array( ( kd + 1 ) * N );
const TAU = new Complex128Array( N - kd );
let idx, i, j;

// Build a small column-major Hermitian matrix A (real diagonal, conjugate-symmetric off-diagonal):
for ( j = 0; j < N; j++ ) {
	for ( i = 0; i < N; i++ ) {
		idx = (j * N) + i;
		if ( i === j ) {
			ar[ 2*idx ] = 10 + i;
			ar[ (2*idx) + 1 ] = 0.0;
		} else if ( i < j ) {
			ar[ 2*idx ] = 1.0 / ( j - i + 1 );
			ar[ (2*idx) + 1 ] = 0.25 / ( j - i + 1 );
		} else {
			ar[ 2*idx ] = 1.0 / ( i - j + 1 );
			ar[ (2*idx) + 1 ] = -0.25 / ( i - j + 1 );
		}
	}
}

// Reduce A to lower Hermitian band form AB:
const info = zhetrd_he2hb( 'column-major', 'lower', N, kd, A, N, AB, kd+1, TAU, 1, null );

console.log( 'info = %d', info );
console.log( 'AB (interleaved re/im) =' );
console.log( reinterpret( AB, 0 ) );
