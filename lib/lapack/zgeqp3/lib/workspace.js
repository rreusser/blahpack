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
import Float64Array from '@stdlib/array/float64/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import { computeWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zgeqp3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {(Complex128Array|null)} WORK - complex workspace of length at least `N+1` (for optimal performance at least `(N+1)*NB`, NB = 32, which enables the blocked path), or
* `null` to allocate the optimum
* @param {(Float64Array|null)} RWORK - caller-owned real workspace, 0 `null`
* to auto-allocate at the minimum required size (`max(1, 2*N)`)
* @returns {{WORK: Complex128Array, RWORK: Float64Array}} the workspace arrays (`WORK`, `RWORK`), each as given or newly allocated
*/
function workspace( M, N, WORK, RWORK ) {
	let minWork, minRWork;

	// The wrapper is the single sanctioned allocation site (base/strided never
	// allocate): allocate the reference's optimal complex WORK, `(N+1)*NB`, and
	// a real RWORK when the caller passes `null`.
	if ( WORK === null || WORK === void 0 ) {
		minWork = computeWorkSize( M, N );
		WORK = new Complex128Array( minWork );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		minRWork = max( 1, 2 * N );
		RWORK = new Float64Array( minRWork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
