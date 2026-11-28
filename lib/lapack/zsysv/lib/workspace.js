/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import ilaenv from './../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zsysv` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the number of linear equations, i.e., the order of the matrix A.
* @param {(Complex128Array|null)} WORK - caller-provided workspace (length at least `1`; a length of at least `N*NB` (NB from ILAENV for zsytrf, 64) enables the full blocked factorization and the zsytrs2 solve, a length below `N` uses the zsytrs solve); `null` allocates the optimal size `max(1,N*NB)`
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT is ZSYTRF's workspace query: N*NB, NB from ILAENV.
		WORK = new Complex128Array( max( 1, N * ilaenv( 1, 'ZSYTRF', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
