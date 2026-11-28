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

import stride2offset from '@stdlib/strided/base/stride2offset/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `ztrsen` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('none'|'eigenvalues'|'subspace'|'both')} job - specifies whether condition numbers are required for the cluster of eigenvalues (S) or the invariant subspace (SEP): `'none'`: none; `'eigenvalues'`: for eigenvalues only (S); `'subspace'`: for invariant subspace only (SEP); `'both'`: for both eigenvalues and invariant subspace (S and SEP).
* @param {Uint8Array} SELECT - sELECT specifies the eigenvalues in the selected cluster.
* @param {integer} strideSELECT - stride length for `SELECT`
* @param {NonNegativeInteger} N - the order of the matrix T.
* @param {(Complex128Array|null)} WORK - caller-provided workspace of at least `LWMIN` elements
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( job, SELECT, strideSELECT, N, WORK ) {
	const oselect = stride2offset( N, strideSELECT );
	if ( WORK === null || WORK === void 0 ) {
		// Fortran LWORK: 1 if JOB = 'N'; M*(N-M) if JOB = 'E'; 2*M*(N-M) if JOB = 'V' or 'B',
		// where M is the number of selected eigenvalues.
		let nsel = 0;
		for ( let i = 0; i < N; i++ ) {
			if ( SELECT[ oselect + ( i * strideSELECT ) ] ) {
				nsel += 1;
			}
		}
		const mult = ( job === 'eigenvalues' ) ? 1 : ( ( job === 'subspace' || job === 'both' ) ? 2 : 0 );
		WORK = new Complex128Array( max( 1, mult * nsel * ( N - nsel ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
