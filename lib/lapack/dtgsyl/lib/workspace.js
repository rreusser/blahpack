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
* Allocates each workspace array `dtgsyl` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - the order of the matrices A and D, and the row dimension of the matrices C, F, R and L.
* @param {NonNegativeInteger} N - the order of the matrices B and E, and the column dimension of the matrices C, F, R and L.
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1, 2*M*N)` when `trans = 'no-transpose'` and `ijob` is 1 or 2, otherwise 1; allocated internally (`max(1, 2*M*N)`) when `null`
* @param {(Int32Array|null)} IWORK - caller-owned integer workspace of at least `M+N+6` elements; allocated internally when `null`
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( M, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, 2 * M * N);
		WORK = new Float64Array( minWork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, M + N + 6 );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
