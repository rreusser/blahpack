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


// MAIN //

/**
* Allocates each workspace array `zhetrd_he2hb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {NonNegativeInteger} kd - number of super-/sub-diagonals of the reduced band matrix
* @param {(Complex128Array|null)} WORK - workspace of at least the reference's minimum (and optimum): `1` when `N <= kd+1`, otherwise `max(1, N*kd + N*max(kd,32) + 2*kd*kd)` complex elements; `null` allocates that size
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, kd, WORK ) {
	let nb;

	if ( WORK === null || WORK === void 0 ) {
		nb = ( kd > 32 ) ? kd : 32;
		WORK = new Complex128Array( ( N <= kd + 1 ) ? 1 : Math.max( 1, (N * kd) + (N * nb) + (2 * kd * kd) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
