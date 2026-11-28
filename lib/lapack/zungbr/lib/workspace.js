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
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import min from '@stdlib/math/base/special/fast/min/lib/index.js';


// VARIABLES //

const NB = 32; // zungqr/zunglq block size


// MAIN //

/**
* Allocates each workspace array `zungbr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('apply-Q'|'apply-P')} vect - `'apply-Q'` to generate Q, `'apply-P'` to generate P^H
* @param {NonNegativeInteger} M - number of rows of the matrix Q or P^H
* @param {NonNegativeInteger} N - number of columns of the matrix Q or P^H
* @param {NonNegativeInteger} K - number of columns/rows in original matrix
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,min(M,N))`; for optimum performance it should hold `min(M,N)*NB` elements (`NB = 32`), which enables the blocked path; if `null`, a workspace of the optimal size is allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( vect, M, N, K, WORK ) {
	let lwkopt;

	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT: the zungqr/zunglq optimum (LDWORK*NB, NB = 32), at least min(M,N):
		if ( vect === 'apply-Q' ) {
			lwkopt = ( M >= K ) ? max( 1, N ) * NB : ( M > 1 ) ? ( M - 1 ) * NB : 1;
		} else {
			lwkopt = ( K < N ) ? max( 1, M ) * NB : ( N > 1 ) ? ( N - 1 ) * NB : 1;
		}
		WORK = new Complex128Array( max( lwkopt, min( M, N ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
