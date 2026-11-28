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
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dggev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` to compute left eigenvectors, `'no-vectors'` to not
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Float64Array|null)} [work=null] - workspace of length at least `max(1,8*N)`; for optimal performance at least `max( 8*N, 7*N + N*NB + TSIZE )` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N*(7+NB)` with the dormqr optimum's T part, which enables the blocked QR steps; or `null` to allocate the optimal size
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( jobvl, N, work ) {
	if ( work === null || work === void 0 ) {
		work = new Float64Array( max( max( 1, 8 * N ), computeOptimalWorkSize( jobvl, N ) ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
