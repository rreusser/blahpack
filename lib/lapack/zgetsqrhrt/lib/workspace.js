/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zgetsqrhrt` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of the matrix `A` (`M >= N`)
* @param {NonNegativeInteger} N - number of columns of the matrix `A`
* @param {integer} mb1 - row block size for the internal TSQR (`mb1 > N`)
* @param {integer} nb1 - column block size for the internal TSQR (`nb1 >= 1`)
* @param {(Complex128Array|null)} WORK - complex workspace array (auto-allocated when `null`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, mb1, nb1, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// N = 0 reads no workspace; one element satisfies base.js's signature.
		let minWork = 1;
		if ( N > 0 ) {
			const nb1local = Math.min( nb1, N );
			const numAllRowBlocks = Math.max( 1, Math.ceil( ( M - N ) / ( mb1 - N ) ) );
			const lwt = numAllRowBlocks * N * nb1local;
			const lw2 = nb1local * Math.max( nb1local, N - nb1local );
			minWork = lwt + ( N * N ) + Math.max( lw2, N );
		}
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
