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
* Allocates each workspace array `dsytri2x` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {(Float64Array|null)} WORK - workspace of length `(N+nb+1)*(nb+3)`
* @param {NonNegativeInteger} nb - block size
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK, nb ) {
	if ( WORK === null || WORK === void 0 ) {
		// Reference WORK is dimensioned ( N+NB+1, NB+3 ) (ticket 0074):
		WORK = new Float64Array( ( N + nb + 1 ) * ( nb + 3 ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
