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
import Float64Array from '@stdlib/array/float64/lib/index.js';
import Int32Array from '@stdlib/array/int32/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zheevr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Complex128Array|null)} WORK - complex workspace of at least `max(1,2*N)` elements; if `null`, a workspace of the reference's optimal size (LWKOPT, with the ZHETRD block size from `ilaenv`) is allocated
* @param {(Float64Array|null)} RWORK - real workspace of at least `max(1,24*N)` elements, or `null` to allocate internally
* @param {(Int32Array|null)} IWORK - integer workspace of at least `max(1,10*N)` elements, or `null` to allocate internally
* @returns {{WORK: Complex128Array, RWORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `RWORK`, `IWORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK, RWORK, IWORK ) {
	// The wrapper is the single sanctioned allocation site (base/strided never
	// allocate): allocate a complex WORK, a real RWORK, and an integer IWORK
	// when the caller passes `null`.
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( computeOptimalWorkSize( uplo, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		RWORK = new Float64Array( Math.max( 1, 24 * N ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		IWORK = new Int32Array( Math.max( 1, 10 * N ) );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
