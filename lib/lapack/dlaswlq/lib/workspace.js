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

// MAIN //

/**
* Allocates each workspace array `dlaswlq` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of the matrix `A` (`M <= N`)
* @param {integer} mb - inner block size (`1 <= mb <= M` when `M > 0`)
* @param {(Float64Array|null)} WORK - workspace array of length at least `mb*M`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, mb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// LWMIN = 1 when MIN(M,N) = 0 (LAPACK 3.12.1), else M*MB
		const minWork = Math.max( 1, mb * M );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
