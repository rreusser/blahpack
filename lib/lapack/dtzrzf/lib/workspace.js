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

// MODULES //

import ilaenv from './../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `dtzrzf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {NonNegativeInteger} N - number of columns of `A`
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,M)` (`1` when `M = N`; for optimal performance at least `M*NB`, which enables the blocked path), or `null` to allocate the optimal size
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Allocate the optimal WORK (the reference's LWKOPT = M*NB), which enables the blocked path
		const NB = ilaenv( 1, 'DGERQF', ' ', M, N, -1, -1 );
		WORK = new Float64Array( Math.max( 1, M * NB ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
