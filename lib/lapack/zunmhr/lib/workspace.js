/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// VARIABLES //

const NBMAX = 64; // The callees' PARAMETER
const TSIZE = ( NBMAX + 1 ) * NBMAX; // The T part of the callees' WORK (LDT = NBMAX+1)


// MAIN //

/**
* Allocates each workspace array `zunmhr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'`: apply Q or Q**H from the Left; `'right'`: apply Q or Q**H from the Right.
* @param {('no-transpose'|'conjugate-transpose')} trans - `'no-transpose'`: apply Q (No transpose) `'conjugate-transpose'`: apply Q**H (Conjugate transpose)
* @param {NonNegativeInteger} M - the number of rows of the matrix C.
* @param {NonNegativeInteger} N - the number of columns of the matrix C.
* @param {integer} ilo - iLO and IHI must have the same values as in the previous call of ZGEHRD.
* @param {integer} ihi - iLO and IHI must have the same values as in the previous call of ZGEHRD.
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,N)` if `side = 'left'` and `max(1,M)` if `side = 'right'` (`nw`, complex elements); the reference's optimum is `nw*NB`, and `nw*NB + TSIZE` elements (`NB = 32`, `TSIZE = 65*64 = 4160`, the zunmqr optimum) enable the full blocked path; if `null`, `nw*NB + TSIZE` elements are allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, trans, M, N, ilo, ihi, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT (nw*NB) predates the T block of zunmqr; allocate the callee's optimum nw*NB + TSIZE instead, which enables the full blocked path:
		WORK = new Complex128Array( computeOptimalWorkSize( side, trans, M, N, ilo, ihi ) + TSIZE );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
