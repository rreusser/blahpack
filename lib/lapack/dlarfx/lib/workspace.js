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
* Allocates each workspace array `dlarfx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - the number of rows of the matrix C.
* @param {NonNegativeInteger} N - the number of columns of the matrix C.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Single sanctioned allocation site (base/strided never allocate). The
		// general-order path needs length N (side='left') or M (side='right');
		// max(1,M,N) is a safe upper bound covering both.
		WORK = new Float64Array( Math.max( 1, M, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
