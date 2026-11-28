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

import Float64Array from '@stdlib/array/float64/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dhseqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the order of the matrix H.
* @param {integer} ilo - it is assumed that H is already upper triangular in rows and columns 1:ILO-1 and IHI+1:N.
* @param {integer} ihi - it is assumed that H is already upper triangular in rows and columns 1:ILO-1 and IHI+1:N.
* @param {(Float64Array|null)} work - workspace of at least `max(1,N)` elements (the reference's minimum), or `null` to allocate the reference's optimum (`max( max(1,N), LWKOPT of DLAQR0 )`)
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( N, ilo, ihi, work ) {
	if ( work === null || work === undefined ) {
		// The reference's optimum (its workspace query), at least its minimum max(1,N):
		work = new Float64Array( computeOptimalWorkSize( N, ilo, ihi ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
