/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zheevx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Complex128Array|null)} WORK - caller-provided workspace of at least the reference's minimum `LWKMIN` elements (`1` when `N <= 1`, `2*N` otherwise); if `null`, a workspace of the reference's optimal size (LWKOPT, with the ZHETRD block size from `ilaenv`) is allocated
* @param {(Float64Array|null)} RWORK - caller-provided workspace of at least `7 * N` elements
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `5 * N` elements
* @returns {{WORK: Complex128Array, RWORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `RWORK`, `IWORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK, RWORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( computeOptimalWorkSize( uplo, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 7 * N );
		RWORK = new Float64Array( minRwork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, 5 * N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
