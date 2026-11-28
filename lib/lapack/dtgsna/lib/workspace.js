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

// MAIN //

/**
* Allocates each workspace array `dtgsna` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('eigenvalues'|'eigenvectors'|'both')} job - specifies the operation type
* @param {NonNegativeInteger} N - number of columns
* @param {(Float64Array|null)} WORK - input array
* @param {(Int32Array|null)} IWORK - output array
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( job, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Reference LWMIN, as strided.js checks it: 2*N*(N+2)+16 when DIF is
		// computed (eigenvectors/both), else N.
		let minWork = 1;
		if ( N > 0 ) {
			minWork = ( job === 'eigenvectors' || job === 'both' ) ? ( 2 * N * ( N + 2 ) ) + 16 : N;
		}
		WORK = new Float64Array( minWork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, N + 6 );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
