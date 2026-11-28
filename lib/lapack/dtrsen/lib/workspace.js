/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MAIN //

/**
* Allocates each workspace array `dtrsen` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('none'|'eigenvalues'|'subspace'|'both')} job - specifies whether condition numbers are required for the cluster of eigenvalues (S) or the invariant subspace (SEP): `'none'`: none; `'eigenvalues'`: for eigenvalues only (S); `'subspace'`: for invariant subspace only (SEP); `'both'`: for both eigenvalues and invariant subspace (S and SEP).
* @param {NonNegativeInteger} N - the order of the matrix T.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `LWMIN` elements
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `LIWMIN` elements
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( job, N, WORK, IWORK ) {
	// The reference minimums depend on the order `M` of the selected cluster
	// (`M*(N-M)`, see strided.js); `floor(N^2/4)` bounds `M*(N-M)` for every `M`.
	const nnmax = Math.floor( ( N * N ) / 4 );
	const wantsp = ( job === 'subspace' || job === 'both' );
	if ( WORK === null || WORK === void 0 ) {
		let minWork = Math.max( 1, N );
		if ( wantsp ) {
			minWork = Math.max( 1, 2 * nnmax );
		} else if ( job === 'eigenvalues' ) {
			minWork = Math.max( 1, nnmax );
		}
		WORK = new Float64Array( minWork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = ( wantsp ) ? Math.max( 1, nnmax ) : 1;
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
