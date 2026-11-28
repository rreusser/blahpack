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
import ilaenv from './../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zsytri2` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`, must match the factorization
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,N)` when `N <= NBMAX`, else `(N+NBMAX+1)*(NBMAX+3)` (allocated internally when `null`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	let nbmax;

	// When not provided, allocate the reference's MINSIZE for the reference's block size.
	if ( WORK === null || WORK === void 0 ) {
		nbmax = ilaenv( 1, 'ZSYTRI2', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );
		WORK = new Complex128Array( ( nbmax >= N ) ? max( 1, N ) : ( N + nbmax + 1 ) * ( nbmax + 3 ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
