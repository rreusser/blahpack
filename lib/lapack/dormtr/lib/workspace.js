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

import { computeOptimalWorkSize } from './base.js';


// VARIABLES //

const NBMAX = 64; // The callees' PARAMETER
const TSIZE = ( NBMAX + 1 ) * NBMAX; // The T part of the callees' WORK (LDT = NBMAX+1)


// MAIN //

/**
* Allocates each workspace array `dormtr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'`: apply Q or Q**T from the Left; `'right'`: apply Q or Q**T from the Right.
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A contains elementary reflectors from DSYTRD; `'lower'`: Lower triangle of A contains elementary reflectors from DSYTRD.
* @param {('no-transpose'|'transpose')} trans - `'no-transpose'`: No transpose, apply Q; `'transpose'`: Transpose, apply Q**T.
* @param {NonNegativeInteger} M - the number of rows of the matrix C.
* @param {NonNegativeInteger} N - the number of columns of the matrix C.
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,N)` if `side = 'left'` and `max(1,M)` if `side = 'right'` (`nw`); the reference's optimum is `nw*NB`, and `nw*NB + TSIZE` elements (`NB = 32`, `TSIZE = 65*64 = 4160`, the dormql/dormqr optimum) enable the full blocked path; if `null`, `nw*NB + TSIZE` elements are allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, uplo, trans, M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT (nw*NB) predates the T block of dormql/dormqr; allocate the callee's optimum nw*NB + TSIZE instead, which enables the full blocked path:
		WORK = new Float64Array( computeOptimalWorkSize( side, uplo, trans, M, N ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
