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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarf1f from '../../zlarf1f/lib/base.js';
import zlarfg from '../../zlarfg/lib/base.js';
const SCRATCH_TAU = new Complex128Array( 1 );
const SCRATCH_TAUv = reinterpret( SCRATCH_TAU, 0 );
/**
* Reduces a complex general matrix to upper Hessenberg form using unblocked algorithm.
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
* @param {Complex128Array} WORK - workspace array
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - offset into WORK
* @returns {integer} info value
*/
function zgehd2( N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	let xStart, oTau, i;
	const tauv = reinterpret( TAU, 0 );

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	for ( i = ilo - 1; i < ihi - 1; i++ ) {
		xStart = Math.min( i + 2, N - 1 );
		oTau = offsetTAU + (i * strideTAU);
		zlarfg( ihi - i - 1, A, offsetA + (( i + 1 ) * strideA1) + (i * strideA2), A, strideA1, offsetA + (xStart * strideA1) + (i * strideA2), TAU, oTau );
		zlarf1f( 'right', ihi, ihi - i - 1, A, strideA1, offsetA + (( i + 1 ) * strideA1) + (i * strideA2), TAU, oTau, A, strideA1, strideA2, offsetA + (( i + 1 ) * strideA2), WORK, strideWork, offsetWork );
		SCRATCH_TAUv[ 0 ] = tauv[ oTau * 2 ];
		SCRATCH_TAUv[ 1 ] = -tauv[ (oTau * 2) + 1 ];
		zlarf1f( 'left', ihi - i - 1, N - i - 1, A, strideA1, offsetA + (( i + 1 ) * strideA1) + (i * strideA2), SCRATCH_TAU, 0, A, strideA1, strideA2, offsetA + (( i + 1 ) * strideA1) + (( i + 1 ) * strideA2), WORK, strideWork, offsetWork );
	}
	return 0;
}
export default zgehd2;
