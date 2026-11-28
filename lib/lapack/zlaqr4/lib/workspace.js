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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zlaqr4` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix H
* @param {integer} ilo - lower index of the active submatrix (1-based)
* @param {NonNegativeInteger} ihi - upper index of the active submatrix (1-based)
* @param {(Complex128Array|null)} WORK - workspace of at least `1` element (the reference's effective minimum: it documents `max(1,N)` but neither checks nor needs it, as it caps the deflation window at `LWORK/2` and the shift count at `2*LWORK/3`; with only a few elements it may not converge and returns `info > 0`, as the reference does), or `null` to allocate the reference's optimum (`max( 3*NSR/2, LWKOPT of ZLAQR2 for the window NWR+1 )`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, ilo, ihi, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum LWKOPT (its workspace query), and at least its documented minimum max(1,N):
		WORK = new Complex128Array( max( max( 1, N ), computeOptimalWorkSize( N, ilo, ihi ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
