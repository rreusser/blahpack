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
* Allocates each workspace array `zsytri2x` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {(Complex128Array|null)} WORK - workspace of logical dimension `(N+nb+1) x (nb+3)` stored column-major
* @param {NonNegativeInteger} nb - block size
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK, nb ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, ( N + nb + 1 ) * ( nb + 3 ) );
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
