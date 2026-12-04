/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable camelcase */

import dlatsqr from './../../dlatsqr/lib/strided.js';
import dorgtsqr_row from './../lib/strided.js';

// Reconstruct Q from a TSQR factorization of an 8-by-3 matrix.
const M = 8;
const N = 3;
const MB = 4;
const NB = 2;
const nblocal = ( NB < N ) ? NB : N;
const numblk = Math.ceil( ( M - N ) / ( MB - N ) );
const lwork = Math.max( 1, nblocal * Math.max( nblocal, N - nblocal ) );
const A = new Float64Array( M * N );
const T = new Float64Array( NB * numblk * N );
const W1 = new Float64Array( NB * N );
const W2 = new Float64Array( lwork );
let i, j;

for ( j = 0; j < N; j++ ) {
	for ( i = 0; i < M; i++ ) {
		A[ i + ( j * M ) ] = ( i === j ) ? ( 4.0 + j ) : ( 1.0 / ( Math.abs( i - j ) + 1 ) ); // eslint-disable-line max-len
	}
}

dlatsqr( M, N, MB, NB, A, 1, M, 0, T, 1, NB, 0, W1, 1, 0 );
dorgtsqr_row( M, N, MB, NB, A, 1, M, 0, T, 1, NB, 0, W2, 1, 0 );

console.log( A ); // eslint-disable-line no-console
