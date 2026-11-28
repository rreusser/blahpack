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
* Allocates each workspace array `zlacrm` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A` and `C`
* @param {NonNegativeInteger} N - number of columns of `A`, `C`, and the order of `B`
* @param {(Float64Array|null)} RWORK - real workspace of length at least `2*M*N`
* @returns {{RWORK: Float64Array}} the workspace arrays (`RWORK`), each as given or newly allocated
*/
function workspace( M, N, RWORK ) {
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 2 * M * N );
		RWORK = new Float64Array( minRwork );
	}
	return {
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
