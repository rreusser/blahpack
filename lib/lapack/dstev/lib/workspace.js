/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MAIN //

/**
* Allocates each workspace array `dstev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the order of the matrix.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `max( 1, 2 * N - 2 )` elements
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, Math.max( 1, 2 * N - 2) );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
