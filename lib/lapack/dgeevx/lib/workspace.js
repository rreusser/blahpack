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
import Int32Array from '@stdlib/array/int32/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dgeevx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` or `'no-vectors'`
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` or `'no-vectors'`
* @param {('none'|'eigenvalues'|'right-vectors'|'both')} sense - `'none'`, `'eigenvalues'`, `'right-vectors'`, or `'both'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {(Float64Array|null)} [work=null] - workspace of at least the reference's minimum (`2*N` without eigenvectors, `3*N` with them, and `N*N + 6*N` when `sense` is `'right-vectors'` or `'both'`, or not `'none'` without eigenvectors), or `null` to allocate the optimum
* @param {(Int32Array|null)} [iwork=null] - caller-provided integer workspace (length at least `max(0, 2*N-2)`, the reference's declared extent `2*N-2`), or `null` to auto-allocate
* @returns {{work: Float64Array, iwork: Int32Array}} the workspace arrays (`work`, `iwork`), each as given or newly allocated
*/
function workspace( jobvl, jobvr, sense, N, work, iwork ) {
	if ( work === null || work === void 0 ) {
		work = new Float64Array( computeOptimalWorkSize( jobvl, jobvr, sense, N ) );
	}
	if ( iwork === null || iwork === void 0 ) {
		iwork = new Int32Array( max( 1, 2 * ( N - 1 ) ) );
	}
	return {
		'work': work,
		'iwork': iwork
	};
}


// EXPORTS //

export default workspace;
