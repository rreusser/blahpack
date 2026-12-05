/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MAIN //

/**
* Allocates each workspace array `zlantr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - the number of rows of the matrix A.
* @param {(Float64Array|null)} WORK - caller-provided workspace
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = M;
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
