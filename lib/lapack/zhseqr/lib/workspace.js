/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zhseqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the order of the matrix H.
* @param {integer} ilo - it is assumed that H is already upper triangular in rows and columns 1:ILO-1 and IHI+1:N.
* @param {integer} ihi - it is assumed that H is already upper triangular in rows and columns 1:ILO-1 and IHI+1:N.
* @param {(Complex128Array|null)} WORK - workspace of at least `max(1,N)` complex elements (the reference's minimum), or `null` to allocate the reference's optimum (`max( max(1,N), LWKOPT of ZLAQR0 )`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, ilo, ihi, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum (its workspace query), at least its minimum max(1,N):
		WORK = new Complex128Array( computeOptimalWorkSize( N, ilo, ihi ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
