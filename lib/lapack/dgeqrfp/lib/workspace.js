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
import Float64Array from '@stdlib/array/float64/lib/index.js';
import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `dgeqrfp` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,N)` (for optimal performance at least `N*NB`, which enables the blocked path), or `null` to allocate the optimal size
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	let lwork;

	if ( WORK === null ) {
		lwork = max( 1, N * ilaenv( 1, 'DGEQRF', ' ', M, N, -1, -1 ) );
		WORK = new Float64Array( lwork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
