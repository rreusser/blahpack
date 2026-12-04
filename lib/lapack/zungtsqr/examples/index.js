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
import zlatsqr from './../../zlatsqr/lib/base.js';
import zungtsqr from './../lib/index.js';

const M = 6;
const N = 2;
const mb = 3;
const nb = 2;
const A = new Complex128Array( M * N );
const Av = reinterpret( A, 0 );
const numblk = Math.ceil( ( M - N ) / ( mb - N ) );
const T = new Complex128Array( nb * numblk * N );
let WORK = new Complex128Array( nb * N );
let idx, i, j;

// Build a small tall panel A (M-by-N), column-major.
for ( j = 0; j < N; j++ ) {
	for ( i = 0; i < M; i++ ) {
		idx = ( ( j * M ) + i ) * 2;
		Av[ idx ] = ( i === j ) ? 5.0 + j : 1.0 / ( Math.abs( i - j ) + 1.0 );
		Av[ idx + 1 ] = -0.1 * ( i - j );
	}
}

// Run zlatsqr to compute the V/T factors of a Tall-Skinny QR.
zlatsqr( M, N, mb, nb, A, 1, M, 0, T, 1, nb, 0, WORK, 1, 0 );

// Build Q in A using zungtsqr (standard interface).
WORK = new Complex128Array( ( M + nb ) * N );
zungtsqr( 'column-major', M, N, mb, nb, A, M, T, nb, WORK );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Equivalent call via the strided interface:
zungtsqr.strided( M, N, mb, nb, A, 1, M, 0, T, 1, nb, 0, WORK, 1, 0 );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
