/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, camelcase */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlarfb_gett` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} K - number of superdiagonals
* @param {(Complex128Array|null)} WORK - output matrix
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, K, WORK, LDWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// WORK is a K-by-max(K,N-K) matrix stored with leading dimension
		// LDWORK; allocate LDWORK*max(K,N-K) complex elements (>= what base
		// indexes for either layout).
		WORK = new Complex128Array( LDWORK * max( 1, max( K, N - K ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
