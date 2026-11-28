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
* Allocates each workspace array `zsytrfRook` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {(Complex128Array|null)} WORK - caller-provided workspace (length at least `1`; a length of at least `N*NB`, with `NB` from `ilaenv` (64), enables the full blocked algorithm, and a shorter one a smaller block size or the unblocked algorithm); `null` allocates the optimal size `max(1,N*NB)`
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( max( 1, N * ilaenv( 1, 'ZSYTRF_ROOK', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) ) ); // the reference's LWKOPT, N*NB
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
