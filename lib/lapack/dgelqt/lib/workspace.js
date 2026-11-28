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


// MAIN //

/**
* Allocates each workspace array `dgelqt` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of the matrix `A`
* @param {NonNegativeInteger} N - number of columns of the matrix `A`
* @param {NonNegativeInteger} mb - block size
* @param {(Float64Array|null)} WORK - workspace array (length `mb*N`)
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, mb, WORK ) {
	const k = ( M < N ) ? M : N;
	if ( WORK === null || WORK === void 0 ) {
		// See strided.js: the trailing `dlarfb` (side='right', rowwise) scratch
		// scales with trailing ROWS, peaking at `(M-min(mb,K))*min(mb,K)`; the
		// reference `mb*N` is a lower bound valid only for M<=N, so take the max.
		const ib0 = ( mb < k ) ? mb : k;
		const peak = ( M - ib0 ) * ib0;
		const minWork = ( k === 0 ) ? 0 : max( mb * N, peak );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
