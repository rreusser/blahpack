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

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dggqrf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the number of rows of the matrices A and B.
* @param {NonNegativeInteger} M - the number of columns of the matrix A.
* @param {NonNegativeInteger} p - the number of columns of the matrix B.
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,N,M,P)`; for optimal performance at least `max( max(N,M,P)*NB, P*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`), the reference's `max(N,M,P)*NB` with the dormqr optimum's T part, which enables the blocked paths; or `null` to allocate the optimal size
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, M, p, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( computeOptimalWorkSize( N, M, p ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
