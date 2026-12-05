/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlamtsqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` to apply Q from the left, `'right'` from the right
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {integer} nb - inner block size used by the compact-WY representation
* @param {(Complex128Array|null)} WORK - workspace buffer (length `>= max(1, N)*nb` when `side='left'`, `>= max(1, M)*nb` when `side='right'`, in complex elements); `null` allocates the reference's LWMIN (LAPACK 3.12.1): `1` when `min(M,N,K) = 0`, otherwise that length
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, K, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		if ( Math.min( M, N, K ) === 0 ) {
			WORK = new Complex128Array( 1 );
		} else {
			WORK = new Complex128Array( ( side === 'left' ) ? N * nb : M * nb );
		}
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
