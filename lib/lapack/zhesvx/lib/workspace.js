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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Float64Array from '@stdlib/array/float64/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zhesvx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('not-factored'|'factored')} fact - specifies whether or not the factored form of A has been supplied on entry. `'factored'`: On entry, AF and IPIV contain the factored form of A. A, AF and IPIV will not be modified. `'not-factored'`: The matrix A will be copied to AF and factored.
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the number of linear equations, i.e., the order of the matrix A.
* @param {(Complex128Array|null)} WORK - complex workspace of at least `max(1,2*N)` elements; for optimum performance, when `fact` is `'not-factored'`, `max(1,2*N,N*NB)` (`NB = 64`, the zhetrf block size from `ilaenv`); if `null`, the optimal size is allocated internally
* @param {(Float64Array|null)} RWORK - real workspace of at least `N` elements; if `null`, allocated internally
* @returns {{WORK: Complex128Array, RWORK: Float64Array}} the workspace arrays (`WORK`, `RWORK`), each as given or newly allocated
*/
function workspace( fact, uplo, N, WORK, RWORK ) {
	// The wrapper is the ONLY allocation site: WORK is complex (the reference's
	// optimum), RWORK is real (N). base.js and strided.js never allocate.
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( computeOptimalWorkSize( fact, uplo, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		RWORK = new Float64Array( max( 1, N ) );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
