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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Float64Array from '@stdlib/array/float64/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dlarfb_gett` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} K - number of superdiagonals
* @param {(Float64Array|null)} WORK - output matrix
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, K, WORK, LDWORK ) {
	// WORK is K-by-max(K,N-K); LDWORK*max(rows,cols) covers either layout.
	if ( WORK === null ) {
		WORK = new Float64Array( LDWORK * max( 1, max( K, N - K ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
