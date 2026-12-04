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
import zlaqz1 from './../lib/index.js';

// Construct a 5x5 complex pencil (A, B) with a small bulge at (2,1).
const N = 5;
const A = new Complex128Array( N * N );
const B = new Complex128Array( N * N );
const Q = new Complex128Array( N * N );
const Z = new Complex128Array( N * N );

let i, j;
for ( j = 0; j < N; j++ ) {
	for ( i = 0; i < N; i++ ) {
		A.set( [ i + ( 2 * j ) + 1, ( i - j ) * 0.3 ], ( j * N ) + i );
		if ( i <= j ) {
			B.set( [ ( i + j + 2 ) * 0.5, ( j - i ) * 0.2 ], ( j * N ) + i );
		}
	}
	Q.set( [ 1.0, 0.0 ], ( j * N ) + j );
	Z.set( [ 1.0, 0.0 ], ( j * N ) + j );
}

// Inject a bulge at (2,1) (0-based):
B.set( [ 0.7, -0.4 ], ( 1 * N ) + 2 );
A.set( [ 1.5, 0.6 ], ( 1 * N ) + 2 );

zlaqz1( 'column-major', true, true, 1, 0, N - 1, N - 1, A, N, B, N, N, 0, Q, N, N, 0, Z, N );

console.log( reinterpret( A, 0 ) );
console.log( reinterpret( B, 0 ) );
