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
* Allocates each workspace array `dorbdb3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - total number of rows
* @param {NonNegativeInteger} P - number of rows in `X11`
* @param {NonNegativeInteger} Q - number of columns
* @param {(Float64Array|null)} WORK - workspace (length at least the reference LWORKMIN `max(P, M-P-1, Q-1) + 1`)
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, P, Q, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWORKOPT:
		WORK = new Float64Array( computeOptimalWorkSize( M, P, Q ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
