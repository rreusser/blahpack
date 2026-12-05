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

// MAIN //

/**
* Allocates each workspace array `dgetsqrhrt` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of the matrix `A` (`M >= N`)
* @param {NonNegativeInteger} N - number of columns of the matrix `A`
* @param {integer} mb1 - TSQR row block size (`mb1 > N`)
* @param {integer} nb1 - TSQR column block size (`nb1 >= 1`)
* @param {(Float64Array|null)} WORK - workspace array
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, mb1, nb1, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const nb1local = Math.min( nb1, N );
		const numAllRowBlocks = Math.max( 1, Math.ceil( ( M - N ) / ( mb1 - N ) ) );
		const lwt = numAllRowBlocks * N * nb1local;
		const lw2 = nb1local * Math.max( nb1local, N - nb1local );
		// LWORKOPT = MAX( 1, LWORKOPT ) (LAPACK 3.12.1): one element at N = 0.
		const minWork = Math.max( 1, lwt + ( N * N ) + Math.max( lw2, N ) );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
