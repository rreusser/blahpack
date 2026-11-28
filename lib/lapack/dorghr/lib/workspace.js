/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dorghr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {integer} ilo - iLO and IHI must have the same values as in the previous call of DGEHRD.
* @param {integer} ihi - iLO and IHI must have the same values as in the previous call of DGEHRD.
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,ihi-ilo)`; for optimum performance it should hold `max(1,ihi-ilo)*NB` elements (`NB = 32`, the dorgqr block size), which enables the blocked path; if `null`, a workspace of the optimal size is allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( ilo, ihi, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT, the dorgqr optimum:
		WORK = new Float64Array( computeOptimalWorkSize( ilo, ihi ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
