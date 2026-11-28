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
* Allocates each workspace array `zbdsqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the order of the matrix B.
* @param {(Float64Array|null)} RWORK - input array
* @returns {{RWORK: Float64Array}} the workspace arrays (`RWORK`), each as given or newly allocated
*/
function workspace( N, RWORK ) {
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 4 * N );
		RWORK = new Float64Array( minRwork );
	}
	return {
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
