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
import zlatsqr from './../lib/index.js';

// 8-by-3 column-major complex matrix (interleaved real/imag pairs):
const M = 8;
const N = 3;
const mb = 4;
const nb = 2;
const A = new Complex128Array( M * N );

// T storage: nb-by-(N * Number_of_row_blocks); Number_of_row_blocks = ceil((M-N)/(mb-N)) = 5.
const T = new Complex128Array( nb * N * 5 );
const WORK = new Complex128Array( nb * N );
let i;

for ( i = 0; i < M * N; i++ ) {
	A.set( [ ( i + 1 ) * 0.5, ( i + 1 ) * 0.1 ], i );
}

const info = zlatsqr( 'column-major', M, N, mb, nb, A, M, T, nb, WORK );
console.log( 'info = %d', info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
