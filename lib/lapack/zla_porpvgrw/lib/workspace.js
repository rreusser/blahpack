/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, camelcase */

// MAIN //

/**
* Allocates each workspace array `zla_porpvgrw` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} ncols - number of columns of the matrix A
* @param {(Float64Array|null)} WORK - workspace array of length at least `2*ncols`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( ncols, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, 2 * ncols );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
