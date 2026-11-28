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

import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const NBMAX = 64;
const TSIZE = 4160; // LDT*NBMAX = 65*64, must match base.js


// MAIN //

/**
* Allocates each workspace array `dgehrd` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} ilo - lower index of the balanced matrix
* @param {integer} ihi - upper index of the balanced matrix
* @param {(Float64Array|null)} WORK - workspace array, or `null` to allocate the optimum; length at least `max( 1, N )`. For optimum performance it should hold `N*NB + TSIZE` elements (TSIZE = 4160), which enables the blocked path
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, ilo, ihi, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Reference optimum LWKOPT = N*NB + TSIZE (enables the blocked path):
		const NB = Math.min( NBMAX, ilaenv( 1, 'DGEHRD', ' ', N, ilo, ihi, -1 ) );
		WORK = new Float64Array( ( N * NB ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
