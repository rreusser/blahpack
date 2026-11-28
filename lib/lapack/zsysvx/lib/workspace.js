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
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zsysvx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('not-factored'|'factored')} fact - specifies whether or not the factored form of A has been supplied on entry. `'factored'`: On entry, AF and IPIV contain the factored form of A. A, AF and IPIV will not be modified. `'not-factored'`: The matrix A will be copied to AF and factored.
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A is stored; `'lower'`: Lower triangle of A is stored.
* @param {NonNegativeInteger} N - the number of linear equations, i.e., the order of the matrix A.
* @param {(Complex128Array|null)} WORK - caller-owned complex workspace, or
* `null` to allocate the reference's optimal size (`max(1,2*N)` complex elements, and
* `N*NB` when `fact` is `'not-factored'`, with `NB = 64` the zsytrf block size from `ilaenv`)
* @param {(Float64Array|null)} RWORK - caller-owned real workspace, or `null`
* to auto-allocate at the minimum required size (`max(1,N)` elements)
* @returns {{WORK: Complex128Array, RWORK: Float64Array}} the workspace arrays (`WORK`, `RWORK`), each as given or newly allocated
*/
function workspace( fact, uplo, N, WORK, RWORK ) {
	// The wrapper is the single sanctioned allocation site (base/strided never
	// allocate): allocate a complex WORK of the reference's optimal size and a
	// real RWORK when the caller passes `null`.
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
