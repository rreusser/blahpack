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
* Allocates each workspace array `dsyevr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `1` element if `N <= 1`, else `26 * N`; if `null`, a workspace of the reference's optimal size (LWKOPT, with the DSYTRD block size from `ilaenv`) is allocated
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `1` element if `N <= 1`, else `10 * N`
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( computeOptimalWorkSize( uplo, N ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = ( N <= 1 ) ? 1 : 10 * N;
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
