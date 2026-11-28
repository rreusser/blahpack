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
import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zungqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of Q (M >= 0)
* @param {NonNegativeInteger} N - number of columns of Q (0 <= N <= M)
* @param {NonNegativeInteger} K - number of elementary reflectors (0 <= K <= N)
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,N)`; `N*NB` (`NB = 32`) enables the blocked path when `K > 128`; if `null`, a workspace of the optimal size is allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, K, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Optimal workspace (reference LWKOPT = max(1,N)*NB), which enables the blocked path:
		WORK = new Complex128Array( max( 1, N ) * ilaenv( 1, 'ZUNGQR', ' ', M, N, K, -1 ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
