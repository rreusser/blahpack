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

// MAIN //

/**
* Allocates each workspace array `dorgtsqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `Q` (`M >= 0`)
* @param {NonNegativeInteger} N - number of columns of `Q` (`0 <= N <= M`)
* @param {integer} nb - column block size used by `dlatsqr` (`nb >= 1`)
* @param {(Float64Array|null)} WORK - workspace of length at least `(M+nb)*N`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, ( M + nb ) * N );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
