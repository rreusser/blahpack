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
* Allocates each workspace array `dlarrf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the tridiagonal matrix
* @param {(Float64Array|null)} work - workspace of length 2*N
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( N, work ) {
	if ( work === null || work === void 0 ) {
		const minWork = Math.max( 1, 2 * N );
		work = new Float64Array( minWork );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
