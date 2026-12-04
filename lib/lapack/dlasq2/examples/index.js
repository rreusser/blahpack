/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq2 from './../lib/index.js';

/**
* Returns the qd array `[ q1, e1, q2, e2, ..., qN ]` (length `4*N`) of an upper bidiagonal matrix with diagonal `[ 4, 3, 2, 1 ]` and superdiagonal `[ 1, 0.5, 0.25 ]`.
*
* @private
* @returns {Float64Array} qd array
*/
function qd() {
	const z = new Float64Array( 16 );
	z.set( [ 16.0, 1.0, 9.0, 0.25, 4.0, 0.0625, 1.0 ] );
	return z;
}

const N = 4;

// Using the standard interface (on exit, `z[0:N]` holds the eigenvalues, i.e. the squared singular values):
let z = qd();
let info = dlasq2( N, z, 1 );
console.log( info, z.subarray( 0, N ) ); // eslint-disable-line no-console

// Using the strided interface:
z = qd();
info = dlasq2.strided( N, z, 1, 0 );
console.log( info, z.subarray( 0, N ) ); // eslint-disable-line no-console
