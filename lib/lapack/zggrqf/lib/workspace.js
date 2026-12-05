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
* Allocates each workspace array `zggrqf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} p - number of rows of B
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,M,P,N)` (complex elements); for optimal performance at least `max( max(M,P,N)*NB, P*NB + TSIZE )` complex elements (`NB = 32` from `ilaenv`, `TSIZE = 4160`): the reference's `max(M,P,N)*NB` with the zunmrq optimum's T part, which enables the blocked paths; or `null` to allocate the optimal size
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, p, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( computeOptimalWorkSize( M, p, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
