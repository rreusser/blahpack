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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import ilaenv from '../../ilaenv/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zgehd2 from '../../zgehd2/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';
import zlahr2 from '../../zlahr2/lib/base.js';
import zlarfb from '../../zlarfb/lib/base.js';
import ztrmm from '../../../blas/ztrmm/lib/base.js';
const NBMAX = 64;
const LDT = NBMAX + 1;
const TSIZE = LDT * NBMAX;
const ONE = new Complex128( 1.0, 0.0 );
const NEGONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)
/**
* Reduces a complex general matrix to upper Hessenberg form using blocked algorithm.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} ilo - lower index of the balanced matrix (0-based)
* @param {integer} ihi - upper index of the balanced matrix (0-based)
* @param {Complex128Array} A - input/output matrix
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Complex128Array} TAU - output array of scalar factors
* @param {integer} strideTAU - stride of TAU
* @param {NonNegativeInteger} offsetTAU - offset into TAU
* @param {Complex128Array} WORK - workspace array; length at least `max( 1, N )`. For optimum performance it should hold `N*NB + TSIZE` elements (TSIZE = 65*64 = 4160), which enables the blocked path; a shorter workspace shrinks NB to `floor( ( lwork - TSIZE ) / N )` or falls back to the unblocked code
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - offset into WORK
* @returns {integer} info value
*/
function zgehrd( N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	let NBMIN, eiR, eiI, IWT, oE, IB, NB, NX, i, j;
	const av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	const tauv = reinterpret( TAU, 0 );

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	for ( i = 0; i < ilo - 1; i++ ) {
		tauv[ (( offsetTAU + (i * strideTAU) ) * 2) ] = 0.0;
		tauv[ (( offsetTAU + (i * strideTAU) ) * 2) + 1 ] = 0.0;
	}
	for ( i = Math.max( 0, ihi - 1 ); i < N - 1; i++ ) {
		tauv[ (( offsetTAU + (i * strideTAU) ) * 2) ] = 0.0;
		tauv[ (( offsetTAU + (i * strideTAU) ) * 2) + 1 ] = 0.0;
	}
	const NH = ihi - ilo + 1;
	if ( NH <= 1 ) {
		return 0;
	}
	// The JS LWORK is the workspace's length (CONVENTIONS W1/W6):
	const lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );

	// Determine the block size, and shrink it to fit LWORK:
	NB = Math.min( NBMAX, ilaenv( 1, 'ZGEHRD', ' ', N, ilo, ihi, -1 ) );
	NBMIN = 2;
	NX = 0;
	if ( NB > 1 && NB < NH ) {
		// Determine when to cross over from blocked to unblocked code (the last block is always handled by the unblocked code):
		NX = Math.max( NB, ilaenv( 3, 'ZGEHRD', ' ', N, ilo, ihi, -1 ) );
		if ( NX < NH && lwork < ( N * NB ) + TSIZE ) {
			// Not enough workspace for the optimal NB: reduce NB, or fall back to unblocked code:
			NBMIN = Math.max( 2, ilaenv( 2, 'ZGEHRD', ' ', N, ilo, ihi, -1 ) );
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
			zlahr2( ihi, i, IB, A, strideA1, strideA2, offsetA + (( i - 1 ) * strideA2), TAU, strideTAU, offsetTAU + (( i - 1 ) * strideTAU), WORK, 1, LDT, offsetWork + IWT, WORK, 1, LDWORK, offsetWork );
			oE = oA + (( i + IB - 1 ) * sa1) + (( i + IB - 2 ) * sa2);
			eiR = av[ oE ];
			eiI = av[ oE + 1 ];
			av[ oE ] = 1.0;
			av[ oE + 1 ] = 0.0;
			zgemm( 'no-transpose', 'conjugate-transpose', ihi, ihi - i - IB + 1, IB, NEGONE, WORK, 1, LDWORK, offsetWork, A, strideA1, strideA2, offsetA + (( i + IB - 1 ) * strideA1) + (( i - 1 ) * strideA2), ONE, A, strideA1, strideA2, offsetA + (( i + IB - 1 ) * strideA2) );
			av[ oE ] = eiR;
			av[ oE + 1 ] = eiI;
			ztrmm( 'right', 'lower', 'conjugate-transpose', 'unit', i, IB - 1, ONE, A, strideA1, strideA2, offsetA + (i * strideA1) + (( i - 1 ) * strideA2), WORK, 1, LDWORK, offsetWork );
			for ( j = 0; j < IB - 1; j++ ) {
				zaxpy( i, NEGONE, WORK, 1, offsetWork + (LDWORK * j), A, strideA1, offsetA + (( i + j ) * strideA2) );
			}
			zlarfb( 'left', 'conjugate-transpose', 'forward', 'columnwise', ihi - i, N - i - IB + 1, IB, A, strideA1, strideA2, offsetA + (i * strideA1) + (( i - 1 ) * strideA2), WORK, 1, LDT, offsetWork + IWT, A, strideA1, strideA2, offsetA + (i * strideA1) + (( i + IB - 1 ) * strideA2), WORK, 1, LDWORK, offsetWork );
		}
	}
	zgehd2( N, i - 1, ihi - 1, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork );
	return 0;
}
export default zgehrd;
