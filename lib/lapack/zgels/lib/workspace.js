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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zgels` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-transpose'|'conjugate-transpose')} trans - `'no-transpose'` or `'conjugate-transpose'`
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {NonNegativeInteger} N - number of columns of `A`
* @param {NonNegativeInteger} nrhs - number of right hand sides (columns of `B`)
* @param {(Complex128Array|null)} WORK - workspace of at least `max(1, MN + max(MN,nrhs))` complex elements (`MN = min(M,N)`); for optimal performance at least `MN + max( MN*NB, nrhs*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`), the reference's `MN + max(MN,nrhs)*NB` with the zunmqr/zunmlq optimum's T part, which enables the blocked paths; or `null` to allocate the optimal size
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( trans, M, N, nrhs, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The wrapper is the single sanctioned allocation site (base/strided never allocate):
		WORK = new Complex128Array( computeOptimalWorkSize( trans, M, N, nrhs ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
