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

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dgeev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` or `'no-vectors'`
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` or `'no-vectors'`
* @param {NonNegativeInteger} N - order of matrix A
* @param {(Float64Array|null)} work - workspace of at least `max(1,3*N)` elements (`max(1,4*N)` with eigenvectors), or `null` to allocate the optimum (see above)
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( jobvl, jobvr, N, work ) {
	if ( work === null || work === void 0 ) {
		work = new Float64Array( computeOptimalWorkSize( jobvl, jobvr, N ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
