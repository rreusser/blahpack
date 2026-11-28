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
import min from '@stdlib/math/base/special/fast/min/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dlaqr3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {integer} ktop - it is assumed that either KTOP = 1 or H(KTOP,KTOP-1)=0.
* @param {NonNegativeInteger} kbot - it is assumed without a check that either KBOT = N or H(KBOT+1,KBOT)=0.
* @param {NonNegativeInteger} nw - deflation window size. 1 <= NW <= (KBOT-KTOP+1).
* @param {(Float64Array|null)} WORK - workspace of length at least `2*JW` (`JW = min(nw, kbot-ktop+1)`, the reference's `2*NW`), or `null` to allocate the reference's optimum (`JW + JW*32 + 4160` for `JW > 2`)
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( ktop, kbot, nw, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum LWKOPT (with the JS callees' optima), and at least its minimum 2*JW:
		WORK = new Float64Array( max( max( 1, 2 * min( nw, kbot - ktop + 1 ) ), computeOptimalWorkSize( nw, ktop, kbot ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
