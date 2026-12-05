/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dlamswlq` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` to apply Q from the left, `'right'` from the right
* @param {NonNegativeInteger} M - number of rows of `C`
* @param {NonNegativeInteger} N - number of columns of `C`
* @param {integer} mb - inner block size of the compact-WY representation
* @param {(Float64Array|null)} WORK - workspace array
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, mb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT (equal to its minimum): N*MB for side = 'left', M*MB for side = 'right'.
		WORK = new Float64Array( computeOptimalWorkSize( side, M, N, mb ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
