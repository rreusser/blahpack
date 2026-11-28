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
* Allocates each workspace array `dgbsvx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the number of linear equations, i.e., the order of the matrix A.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `max( 1, 3 * N )` elements
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, 3*N );
		WORK = new Float64Array( minWork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
