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


// MAIN //

/**
* Allocates each workspace array `dlaqz4` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrices
* @param {NonNegativeInteger} nblock_desired - desired size of the computational windows
* @param {(Float64Array|null)} WORK - workspace of size at least `N * nblockDesired`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, nblock_desired, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Fortran: LWORK >= N*NBLOCK_DESIRED
		WORK = new Float64Array( max( 1, N * nblock_desired ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
