/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zlaqr3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {integer} ktop - first index in the active block of `H`
* @param {NonNegativeInteger} kbot - last index in the active block of `H`
* @param {NonNegativeInteger} nw - deflation window size
* @param {(Complex128Array|null)} WORK - workspace of length at least `2*JW` (`JW = min(nw, kbot-ktop+1)`, the reference's `2*NW`), or `null` to allocate the reference's optimum (`JW + JW*32 + 4160` for `JW > 2`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( ktop, kbot, nw, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum LWKOPT (with the JS callees' optima), and at least its minimum 2*JW:
		WORK = new Complex128Array( Math.max( Math.max( 1, 2 * Math.min( nw, kbot - ktop + 1 ) ), computeOptimalWorkSize( nw, ktop, kbot ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
