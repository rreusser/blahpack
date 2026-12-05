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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zungl2` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of Q (0 <= M <= N)
* @param {(Complex128Array|null)} WORK - input array
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, M );
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
