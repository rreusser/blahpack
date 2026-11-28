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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import ilaenv from './../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `dlatrs3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {(Float64Array|null)} work - workspace of length >= `nba*max(nba, min(nrhs, 32)) + nba*nba` (the reference's LSCALE + LANRM, also its optimum) where `NB = min( 64, max( 8, ILAENV( 1, 'DLATRS', ... ) ) )` (32) and `nba = max( 1, ceil(N/NB) )`; if `null`, that size is allocated
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( N, nrhs, work ) {
	if ( work === null || work === void 0 ) {
		// The reference's LSCALE + LANRM (its minimum and optimum):
		const nb = Math.min( 64, max( 8, ilaenv( 1, 'DLATRS', '', N, N, -1, -1 ) ) );
		const nba = max( 1, Math.ceil( N / nb ) );
		work = new Float64Array( ( nba * max( nba, Math.min( nrhs, 32 ) ) ) + ( nba * nba ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
