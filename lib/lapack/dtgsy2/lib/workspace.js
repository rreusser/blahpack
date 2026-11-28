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
* Allocates each workspace array `dtgsy2` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - the order of A and D, and the row dimension of C, F, R and L.
* @param {NonNegativeInteger} N - the order of B and E, and the column dimension of C, F, R and L.
* @param {(Int32Array|null)} IWORK - caller-owned integer workspace of length M+N+2 (allocated internally when `null`)
* @returns {{IWORK: Int32Array}} the workspace arrays (`IWORK`), each as given or newly allocated
*/
function workspace( M, N, IWORK ) {
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, M + N + 2 );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
