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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zgelqf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,M)` (for optimal performance at least `M*NB`, which enables the blocked path), or `null` to allocate the optimal size
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	let lwork;

	if ( WORK === null || WORK === void 0 ) {
		// The wrapper is the single sanctioned allocation site (base/strided never
		// allocate). The optimal size, M*NB, enables the blocked path.
		lwork = max( 1, M * ilaenv( 1, 'ZGELQF', ' ', M, N, -1, -1 ) );
		WORK = new Complex128Array( lwork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
