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
* Allocates each workspace array `dstemr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {string} jobz - `'no-vectors'` or `'compute-vectors'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {(Float64Array|null)} WORK - workspace of length `18*N` (`jobz = 'compute-vectors'`) or `12*N`, or `null` to allocate one
* @param {(Int32Array|null)} IWORK - integer workspace of length `10*N` (`jobz = 'compute-vectors'`) or `8*N`, or `null` to allocate one
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( jobz, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( Math.max( 1, ( ( jobz === 'compute-vectors' ) ? 18 : 12 ) * N ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		IWORK = new Int32Array( Math.max( 1, ( ( jobz === 'compute-vectors' ) ? 10 : 8 ) * N ) );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
