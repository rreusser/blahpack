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
import Float64Array from '@stdlib/array/float64/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlarcm` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A` and `C`
* @param {NonNegativeInteger} N - number of columns of `B` and `C`
* @param {(Float64Array|null)} RWORK - real workspace of length at least `2*M*N`
* @returns {{RWORK: Float64Array}} the workspace arrays (`RWORK`), each as given or newly allocated
*/
function workspace( M, N, RWORK ) {
	// RWORK has length 2*M*N.
	if ( RWORK === null ) {
		RWORK = new Float64Array( max( 1, 2 * M * N ) );
	}
	return {
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
