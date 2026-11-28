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
* Allocates each workspace array `dggbal` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('none'|'permute'|'scale'|'both')} job - `'none'`, `'permute'`, `'scale'`, or `'both'`
* @param {NonNegativeInteger} N - order of matrices
* @param {(Float64Array|null)} WORK - workspace array
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( job, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = ( job === 'scale' || job === 'both' ) ? Math.max( 1, 6*N ) : 1;
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
