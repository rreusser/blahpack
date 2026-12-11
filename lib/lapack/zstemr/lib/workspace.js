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
* Allocates each workspace array `zstemr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {string} jobz - `'no-vectors'` or `'compute-vectors'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {(Float64Array|null)} WORK - workspace of length `18*N` for `jobz` `'compute-vectors'`, `12*N` otherwise
* @param {(Int32Array|null)} IWORK - workspace of length `10*N` for `jobz` `'compute-vectors'`, `8*N` otherwise
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( jobz, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, ( jobz === 'compute-vectors' ) ? 18 * N : 12 * N );
		WORK = new Float64Array( minWork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, ( jobz === 'compute-vectors' ) ? 10 * N : 8 * N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
