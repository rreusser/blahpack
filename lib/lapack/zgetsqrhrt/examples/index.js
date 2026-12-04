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
import { reinterpret } from '../../../util.js';
import zgetsqrhrt from './../lib/index.js';

// Build a diagonally-dominant 6-by-3 complex matrix in column-major order.
const M = 6;
const N = 3;
const A = new Complex128Array( M * N );
const view = reinterpret( A, 0 );
const T = new Complex128Array( 2 * 3 );
let i, j;

for ( j = 0; j < N; j++ ) {
	for ( i = 0; i < M; i++ ) {
		if ( i === j ) {
			view[ ( ( ( j * M ) + i ) * 2 ) ] = 4.0 + ( j + 1 );
			view[ ( ( ( j * M ) + i ) * 2 ) + 1 ] = 0.1 * ( j + 1 );
		} else {
			view[ ( ( ( j * M ) + i ) * 2 ) ] = 1.0 / ( Math.abs( i - j ) + 1 );
			view[ ( ( ( j * M ) + i ) * 2 ) + 1 ] = 0.05 * ( i - j );
		}
	}
}

zgetsqrhrt( 'column-major', M, N, 4, 2, 2, A, M, T, 2, null );

console.log( A ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
