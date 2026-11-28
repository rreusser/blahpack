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

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dorgtr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper or lower triangle was used in DSYTRD (`'upper'` or `'lower'`)
* @param {NonNegativeInteger} N - order of the matrix Q
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,N-1)`; for optimum performance it should hold `(N-1)*NB` elements (`NB = 32`, the dorgql/dorgqr block size), which enables the blocked path; if `null`, a workspace of the optimal size is allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT, the dorgql/dorgqr optimum:
		WORK = new Float64Array( computeOptimalWorkSize( uplo, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
