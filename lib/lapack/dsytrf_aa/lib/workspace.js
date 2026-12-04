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

import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `dsytrfAa` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {(Float64Array|null)} WORK - caller-provided workspace (length at least the reference's minimum, `1` if `N <= 1` and `2*N` otherwise; a length of at least `N*(1+NB)` with `NB` from `ilaenv` (64) enables the full block size, and a shorter one a smaller block size); `null` allocates the reference's optimal size, `1` if `N <= 1` and `N*(1+NB)` otherwise
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT: 1 for N <= 1, else (NB+1)*N.
		WORK = new Float64Array( ( N <= 1 ) ? 1 : N * ( ilaenv( 1, 'DSYTRF_AA', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) + 1 ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
