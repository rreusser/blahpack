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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zgsvj1` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {(Complex128Array|null)} WORK - workspace of at least `M` complex elements (the reference's LWORK >= M); if `null`, `max( 1, M )` are allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( max( 1, M ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
