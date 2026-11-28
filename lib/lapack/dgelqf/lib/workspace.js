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
import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `dgelqf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows in A
* @param {NonNegativeInteger} N - number of columns in A
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,M)` (for optimal performance at least `M*NB`, which enables the blocked path), or `null` to allocate the optimal size
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( max( 1, M * ilaenv( 1, 'DGELQF', ' ', M, N, -1, -1 ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
