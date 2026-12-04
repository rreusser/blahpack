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
* Allocates each workspace array `dsytri3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - specifies the operation type
* @param {NonNegativeInteger} N - number of columns
* @param {(Float64Array|null)} WORK - workspace of length at least `(N+NB+1)*(NB+3)` with `NB = max(1, ILAENV(1, 'DSYTRI_3', ...))` (the reference's minimum, `1` when `N = 0`); if `null`, that size is allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	let nb;

	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT (also its minimum): 1 for N = 0, else (N+NB+1)*(NB+3).
		if ( N === 0 ) {
			WORK = new Float64Array( 1 );
		} else {
			nb = Math.max( 1, ilaenv( 1, 'DSYTRI_3', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) );
			WORK = new Float64Array( ( N+nb+1 ) * ( nb+3 ) );
		}
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
