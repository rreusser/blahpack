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
import daxpy from '../../../blas/daxpy/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import dgehd2 from '../../dgehd2/lib/base.js';
import dgemm from '../../../blas/dgemm/lib/base.js';
import dlahr2 from '../../dlahr2/lib/base.js';
import dlarfb from '../../dlarfb/lib/base.js';
import dtrmm from '../../../blas/dtrmm/lib/base.js';
const NBMAX = 64;
const LDT = NBMAX + 1;
const TSIZE = LDT * NBMAX;
/**
* Reduces a real general matrix to upper Hessenberg form using blocked algorithm.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} ilo - lower index of the balanced matrix (0-based)
* @param {integer} ihi - upper index of the balanced matrix (0-based)
* @param {Float64Array} A - input/output matrix
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Float64Array} TAU - output array of scalar factors
* @param {integer} strideTAU - stride of TAU
* @param {NonNegativeInteger} offsetTAU - offset into TAU
* @param {Float64Array} WORK - workspace array; length at least `max( 1, N )`. For optimum performance it should hold `N*NB + TSIZE` elements (TSIZE = 65*64 = 4160), which enables the blocked path; a shorter workspace shrinks NB to `floor( ( lwork - TSIZE ) / N )` or falls back to the unblocked code
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - offset into WORK
* @returns {integer} info value
*/
function dgehrd( N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	let NBMIN, IWT, oE, IB, NB, NX, ei, i, j;
	const sa1 = strideA1;
	const sa2 = strideA2;
	const oA = offsetA;

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	for ( i = 0; i < ilo - 1; i++ ) {
		TAU[ offsetTAU + (i * strideTAU) ] = 0.0;
	}
	for ( i = Math.max( 0, ihi - 1 ); i < N - 1; i++ ) {
		TAU[ offsetTAU + (i * strideTAU) ] = 0.0;
	}
	const NH = ihi - ilo + 1;
	if ( NH <= 1 ) {
		return 0;
	}
	// The JS LWORK is the workspace's length (CONVENTIONS W1/W6):
	const lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );

	// Determine the block size, and shrink it to fit LWORK:
	NB = Math.min( NBMAX, ilaenv( 1, 'DGEHRD', ' ', N, ilo, ihi, -1 ) );
	NBMIN = 2;
	NX = 0;
	if ( NB > 1 && NB < NH ) {
		// Determine when to cross over from blocked to unblocked code (the last block is always handled by the unblocked code):
		NX = Math.max( NB, ilaenv( 3, 'DGEHRD', ' ', N, ilo, ihi, -1 ) );
		if ( NX < NH && lwork < ( N * NB ) + TSIZE ) {
			// Not enough workspace for the optimal NB: reduce NB, or fall back to unblocked code:
			NBMIN = Math.max( 2, ilaenv( 2, 'DGEHRD', ' ', N, ilo, ihi, -1 ) );
			if ( lwork >= ( N * NBMIN ) + TSIZE ) {
				NB = Math.floor( ( lwork - TSIZE ) / N );
			} else {
				NB = 1;
			}
		}
	}
	const LDWORK = N;
	if ( NB < NBMIN || NB >= NH ) {
		i = ilo;
	} else {
		// T is stored after the N-by-NB panel, in the TSIZE part of WORK (reference layout):
		IWT = N * NB;
		for ( i = ilo; i <= ihi - 1 - NX; i += NB ) {
			IB = Math.min( NB, ihi - i );
			dlahr2( ihi, i, IB, A, strideA1, strideA2, offsetA + (( i - 1 ) * strideA2), TAU, strideTAU, offsetTAU + (( i - 1 ) * strideTAU), WORK, 1, LDT, offsetWork + IWT, WORK, 1, LDWORK, offsetWork );
			oE = oA + (( i + IB - 1 ) * sa1) + (( i + IB - 2 ) * sa2);
			ei = A[ oE ];
			A[ oE ] = 1.0;
			dgemm( 'no-transpose', 'transpose', ihi, ihi - i - IB + 1, IB, -1.0, WORK, 1, LDWORK, offsetWork, A, strideA1, strideA2, offsetA + (( i + IB - 1 ) * strideA1) + (( i - 1 ) * strideA2), 1.0, A, strideA1, strideA2, offsetA + (( i + IB - 1 ) * strideA2) );
			A[ oE ] = ei;
			dtrmm( 'right', 'lower', 'transpose', 'unit', i, IB - 1, 1.0, A, strideA1, strideA2, offsetA + (i * strideA1) + (( i - 1 ) * strideA2), WORK, 1, LDWORK, offsetWork );
			for ( j = 0; j < IB - 1; j++ ) {
				daxpy( i, -1.0, WORK, 1, offsetWork + (LDWORK * j), A, strideA1, offsetA + (( i + j ) * strideA2) );
			}
			dlarfb( 'left', 'transpose', 'forward', 'columnwise', ihi - i, N - i - IB + 1, IB, A, strideA1, strideA2, offsetA + (i * strideA1) + (( i - 1 ) * strideA2), WORK, 1, LDT, offsetWork + IWT, A, strideA1, strideA2, offsetA + (i * strideA1) + (( i + IB - 1 ) * strideA2), WORK, 1, LDWORK, offsetWork );
		}
	}
	dgehd2( N, i - 1, ihi - 1, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork );
	return 0;
}
export default dgehrd;
