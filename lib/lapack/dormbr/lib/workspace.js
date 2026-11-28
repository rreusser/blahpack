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

import Float64Array from '@stdlib/array/float64/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// VARIABLES //

const NBMAX = 64; // The callees' PARAMETER
const TSIZE = ( NBMAX + 1 ) * NBMAX; // The T part of the callees' WORK (LDT = NBMAX+1)


// MAIN //

/**
* Allocates each workspace array `dormbr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('apply-Q'|'apply-P')} vect - `'apply-Q'` to apply Q, `'apply-P'` to apply P^T
* @param {OperationSide} side - `'left'` or `'right'`
* @param {('no-transpose'|'transpose')} trans - `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {(Float64Array|null)} WORK - workspace of length at least `max(1,N)` if `side = 'left'` and `max(1,M)` if `side = 'right'` (`nw`); the reference's optimum is `nw*NB`, and `nw*NB + TSIZE` elements (`NB = 32`, `TSIZE = 65*64 = 4160`, the dormqr/dormlq optimum) enable the full blocked path; if `null`, `nw*NB + TSIZE` elements are allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( vect, side, trans, M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT (nw*NB) predates the T block of dormqr/dormlq; allocate the callee's optimum nw*NB + TSIZE instead, which enables the full blocked path:
		WORK = new Float64Array( computeOptimalWorkSize( vect, side, trans, M, N ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
