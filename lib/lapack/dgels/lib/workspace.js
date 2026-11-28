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

import Float64Array from '@stdlib/array/float64/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dgels` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-transpose'|'transpose')} trans - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {NonNegativeInteger} nrhs - number of right hand sides (columns of B)
* @param {(Float64Array|null)} work - workspace of length at least `max(1, MN + max(MN,nrhs))` (`MN = min(M,N)`); for optimal performance at least `MN + max( MN*NB, nrhs*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`); or `null` to allocate the optimal size
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( trans, M, N, nrhs, work ) {
	if ( work === null || work === void 0 ) {
		work = new Float64Array( computeOptimalWorkSize( trans, M, N, nrhs ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
