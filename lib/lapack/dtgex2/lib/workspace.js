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
* Allocates each workspace array `dtgex2` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} n1 - the order of the first block (A11, B11).
* @param {NonNegativeInteger} n2 - the order of the second block (A22, B22).
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1, N*(n1+n2), (n1+n2)*(n1+n2)*2)` (none when `N <= 1`, `n1 = 0` or `n2 = 0`), or `null` to allocate it
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, n1, n2, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, N * (n2 + n1), (n2 + n1) * (n2 + n1) * 2 );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
