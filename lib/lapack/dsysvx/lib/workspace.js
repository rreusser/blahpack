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
* Allocates each workspace array `dsysvx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('not-factored'|'factored')} fact - specifies whether or not the factored form of A has been supplied on entry. `'factored'`: On entry, AF and IPIV contain the factored form of A. AF and IPIV will not be modified. `'not-factored'`: The matrix A will be copied to AF and factored.
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the number of linear equations, i.e., the order of the matrix A.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `max( 1, 3 * N )` elements; for optimum performance, when `fact` is `'not-factored'`, `max( 1, 3 * N, N * NB )` (`NB = 64`, the dsytrf block size from `ilaenv`); or `null` to allocate the optimal size
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( fact, uplo, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( computeOptimalWorkSize( fact, uplo, N ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
