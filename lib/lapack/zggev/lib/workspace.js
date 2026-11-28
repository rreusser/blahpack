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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Float64Array from '@stdlib/array/float64/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zggev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'no-vectors'` or `'compute-vectors'`
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Complex128Array|null)} [work=null] - complex workspace of length at least `max(1,2*N)`; for optimal performance at least `N + N*NB + TSIZE` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N + N*NB` with the zunmqr optimum's T part, which enables the blocked QR steps; or `null` to allocate the optimal size
* @param {(Float64Array|null)} [rwork=null] - caller-provided real workspace (length >= max(1,8*N)), or `null` to auto-allocate
* @returns {{work: Complex128Array, rwork: Float64Array}} the workspace arrays (`work`, `rwork`), each as given or newly allocated
*/
function workspace( jobvl, N, work, rwork ) {
	let lrwork;

	if ( work === null || work === void 0 ) {
		work = new Complex128Array( computeOptimalWorkSize( jobvl, N ) );
	}
	if ( rwork === null || rwork === void 0 ) {
		lrwork = max( 1, 8 * N );
		rwork = new Float64Array( lrwork );
	}
	return {
		'work': work,
		'rwork': rwork
	};
}


// EXPORTS //

export default workspace;
