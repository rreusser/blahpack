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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dgsvj0` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {(Float64Array|null)} work - workspace of at least `M` elements (the reference's LWORK >= M); if `null`, `max( 1, M )` are allocated
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( M, work ) {
	if ( work === null || work === void 0 ) {
		work = new Float64Array( max( 1, M ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
