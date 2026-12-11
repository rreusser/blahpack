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

import zunmqr from '../../zunmqr/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `nw*NB` (`nw = max(1,N)` for `side = 'left'` and `max(1,M)` for `side = 'right'`), with `NB` the ZUNMQR block size.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {('no-transpose'|'conjugate-transpose')} trans - whether to apply the matrix or its transpose
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {integer} ilo - 1-based lower index from the Hessenberg reduction
* @param {integer} ihi - 1-based upper index from the Hessenberg reduction
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( side, trans, M, N, ilo, ihi ) {
	let nb;
	const opts = side.charAt( 0 ).toUpperCase() + trans.charAt( 0 ).toUpperCase();
	const nh = ihi - ilo;
	if ( side === 'left' ) {
		nb = ilaenv( 1, 'ZUNMQR', opts, nh, N, nh, -1 );
		return Math.max( 1, N ) * nb;
	}
	nb = ilaenv( 1, 'ZUNMQR', opts, M, nh, nh, -1 );
	return Math.max( 1, M ) * nb;
}


// MAIN //

/**
* Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from a Hessenberg reduction.
*
*   SIDE = 'L'      SIDE = 'R'
*   TRANS = 'N':    Q · C            C · Q
*   TRANS = 'C':    Qᴴ · C           C · Qᴴ
*
* where Q is a complex unitary matrix of order nq, with nq = M if
* SIDE = 'L' and nq = N if SIDE = 'R'. Q is defined as the product of
* IHI-ILO elementary reflectors, as returned by zgehrd:
*
*   Q = H(ilo) H(ilo+1) ... H(ihi-1)
*
* @private
* @param {OperationSide} side - 'left' to apply Q from left, 'right' from right
* @param {('no-transpose'|'conjugate-transpose')} trans - 'no-transpose' for Q, 'conjugate-transpose' for Q^H
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {integer} ilo - 0-based lower index from zgehrd (0 <= ilo <= ihi)
* @param {integer} ihi - 0-based upper index from zgehrd
* @param {Complex128Array} A - matrix containing reflectors from zgehrd
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Complex128Array} TAU - scalar factors of the elementary reflectors
* @param {integer} strideTAU - stride for TAU
* @param {NonNegativeInteger} offsetTAU - starting index for TAU
* @param {Complex128Array} C - input/output M-by-N matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - starting index for C
* @param {Complex128Array} WORK - workspace of length at least `max(1,N)` if `side = 'left'` and `max(1,M)` if `side = 'right'` (`nw`, complex elements); the reference's optimum is `nw*NB`, and `nw*NB + TSIZE` elements (`NB = 32`, `TSIZE = 65*64 = 4160`, the zunmqr optimum) enable the full blocked path
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} info - 0 if successful
*/
function zunmhr( side, trans, M, N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	let mi, ni, ic, jc;

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	// NH = IHI - ILO: number of elementary reflectors
	const nh = ihi - ilo;

	const left = ( side === 'left' );

	// Quick return if possible
	if ( M === 0 || N === 0 || nh === 0 ) {
		return 0;
	}

	if ( left ) {
		// Apply Q to C(ILO+1:IHI, 1:N) — in 0-based: rows ILO..IHI-1
		mi = nh;
		ni = N;
		ic = ilo;   // 0-based row start (Fortran ILO+1 is 1-based -> ILO in 0-based)
		jc = 0;     // 0-based col start
	} else {
		// Apply Q to C(1:M, ILO+1:IHI) — in 0-based: cols ILO..IHI-1
		mi = M;
		ni = nh;
		ic = 0;     // 0-based row start
		jc = ilo;   // 0-based col start (Fortran ILO+1 is 1-based -> ILO in 0-based)
	}

	// Call zunmqr with the submatrix A(ILO+1:IHI, ILO:IHI-1) and TAU(ILO:IHI-1)
	// In Fortran 1-based: A(ILO+1, ILO), TAU(ILO), C(I1, I2)
	// In 0-based: A row ILO, col ILO-1; TAU index ILO-1; C row ic, col jc
	return zunmqr(
		side, trans, mi, ni, nh,
		A, strideA1, strideA2, offsetA + ( ilo * strideA1 ) + ( ( ilo - 1 ) * strideA2 ),
		TAU, strideTAU, offsetTAU + ( ( ilo - 1 ) * strideTAU ),
		C, strideC1, strideC2, offsetC + ( ic * strideC1 ) + ( jc * strideC2 ),
		WORK, strideWork, offsetWork
	);
}


// EXPORTS //

export default zunmhr;
export { computeOptimalWorkSize };
