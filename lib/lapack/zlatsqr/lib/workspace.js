/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlatsqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of the matrix `A`
* @param {NonNegativeInteger} N - number of columns of the matrix `A`
* @param {integer} nb - column block size (`1 <= nb <= N` when `N > 0`)
* @param {(Complex128Array|null)} WORK - workspace array of length at least `nb*N`; `null` allocates the reference's LWMIN (LAPACK 3.12.1): `1` when `min(M,N) = 0`, otherwise `nb*N`
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = ( Math.min( M, N ) === 0 ) ? 1 : nb * N;
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
