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

import { selectedDimension, computeMinimalWorkSize, computeOptimalIworkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dtgsen` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {integer} ijob - specifies whether condition numbers are required for the cluster of eigenvalues (PL and PR) or the deflating subspaces (Difu and Difl): =0: Only reorder w.r.t. SELECT.
* @param {Uint8Array} SELECT - input array
* @param {integer} strideSELECT - stride length for `SELECT`
* @param {NonNegativeInteger} N - number of columns
* @param {Float64Array} A - input matrix
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,4N+16)`; for `ijob` 1, 2 or 4, also `2*M*(N-M) + 1` when `M*(N-M) > 0` (the reference documents `2*M*(N-M)`, but its DTGSYL calls get `LWORK - 2*M*(N-M)` and reject less than 1); for `ijob` 3 or 5, also `4*M*(N-M)`; M is the dimension of the selected deflating subspaces, or `null` to allocate it (the reference's optimum, raised to that minimum)
* @param {(Int32Array|null)} IWORK - integer workspace of length at least 1; for `ijob` 1, 2 or 4, `max(1,N+6)`; for `ijob` 3 or 5, `max(1,2*M*(N-M),N+6)`, or `null` to allocate the reference's optimum
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( order, ijob, SELECT, strideSELECT, N, A, LDA, WORK, IWORK ) {
	let sa1, sa2;

	if ( order === 'column-major' ) {
		sa1 = 1;
		sa2 = LDA;
	} else {
		sa1 = LDA;
		sa2 = 1;
	}
	// The reference's LWMIN and LIWMIN (also what its workspace query returns), from the dimension M of the selected subspaces; WORK is raised to the 2M(N-M)+1 its DTGSYL calls need:
	const m = selectedDimension( N, SELECT, strideSELECT, 0, A, sa1, sa2, 0 );
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( computeMinimalWorkSize( ijob, N, m ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		IWORK = new Int32Array( computeOptimalIworkSize( ijob, N, m ) );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
