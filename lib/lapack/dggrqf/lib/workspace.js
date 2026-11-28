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
* Allocates each workspace array `dggrqf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} p - number of rows of B
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {(Float64Array|null)} work - workspace of length at least `max(1,M,P,N)`; for optimal performance at least `max( max(M,P,N)*NB, P*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`): the reference's `max(M,P,N)*NB` with the dormrq optimum's T part, which enables the blocked paths; or `null` to allocate the optimal size
* @returns {{work: Float64Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( M, p, N, work ) {
	if ( work === null ) {
		work = new Float64Array( computeOptimalWorkSize( M, p, N ) );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
