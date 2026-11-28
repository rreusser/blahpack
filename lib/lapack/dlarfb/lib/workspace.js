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
* Allocates each workspace array `dlarfb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {(Float64Array|null)} WORK - input matrix
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, K, WORK, LDWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, LDWORK * Math.max( K, ( side === 'left' ) ? N : M ) ); // LDWORK-by-K (column-major) or (N or M)-by-LDWORK (row-major)
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
