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
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zlacgv from '../../zlacgv/lib/base.js';
import zlarfg from '../../zlarfg/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import ztrmm from '../../../blas/ztrmm/lib/base.js';
import ztrmv from '../../../blas/ztrmv/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const NEG_TAU = { 're': 0.0, 'im': 0.0 }; // negTau
const ZERO = new Complex128( 0.0, 0.0 );
const ONE = new Complex128( 1.0, 0.0 );
const NEGONE = new Complex128( -1.0, -0.0 ); // the reference's -ONE with ONE = (1, 0): negating gives (-1, -0)
/**
* Reduces the first nb columns of a complex general rectangular matrix to upper trapezoidal form.
*
* @private
* @param {NonNegativeInteger} N - number of rows
* @param {NonNegativeInteger} K - offset for the reduction
* @param {NonNegativeInteger} nb - number of columns to reduce
* @param {Complex128Array} A - input/output matrix
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Complex128Array} tau - output array of scalar factors
* @param {integer} strideTAU - stride of tau
* @param {NonNegativeInteger} offsetTAU - offset into tau
* @param {Complex128Array} T - output upper triangular factor
* @param {integer} strideT1 - first stride of T
* @param {integer} strideT2 - second stride of T
* @param {NonNegativeInteger} offsetT - offset into T
* @param {Complex128Array} Y - output matrix
* @param {integer} strideY1 - first stride of Y
* @param {integer} strideY2 - second stride of Y
* @param {NonNegativeInteger} offsetY - offset into Y
* @returns {Complex128Array}
*/
function zlahr2( N, K, nb, A, strideA1, strideA2, offsetA, tau, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT, Y, strideY1, strideY2, offsetY ) {
	let oTau, eiR, eiI, oTi, oE, tv, i;
	if ( N <= 1 ) {
		return Y;
	}
	const av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	const tauv = reinterpret( tau, 0 );
	eiR = 0.0;
	eiI = 0.0;
	for ( i = 0; i < nb; i++ ) {
		if ( i > 0 ) {
			zlacgv( i, A, strideA2, offsetA + (( K + i - 1 ) * strideA1) );
			zgemv( 'no-transpose', N - K, i, NEGONE, Y, strideY1, strideY2, offsetY + (K * strideY1), A, strideA2, offsetA + (( K + i - 1 ) * strideA1), ONE, A, strideA1, offsetA + (K * strideA1) + (i * strideA2) );
			zlacgv( i, A, strideA2, offsetA + (( K + i - 1 ) * strideA1) );
			zcopy( i, A, strideA1, offsetA + (K * strideA1) + (i * strideA2), T, strideT1, offsetT + (( nb - 1 ) * strideT2) );
			ztrmv( 'lower', 'conjugate-transpose', 'unit', i, A, strideA1, strideA2, offsetA + (K * strideA1), T, strideT1, offsetT + (( nb - 1 ) * strideT2) );
			zgemv( 'conjugate-transpose', N - K - i, i, ONE, A, strideA1, strideA2, offsetA + (( K + i ) * strideA1), A, strideA1, offsetA + (( K + i ) * strideA1) + (i * strideA2), ONE, T, strideT1, offsetT + (( nb - 1 ) * strideT2) );
			ztrmv( 'upper', 'conjugate-transpose', 'non-unit', i, T, strideT1, strideT2, offsetT, T, strideT1, offsetT + (( nb - 1 ) * strideT2) );
			zgemv( 'no-transpose', N - K - i, i, NEGONE, A, strideA1, strideA2, offsetA + (( K + i ) * strideA1), T, strideT1, offsetT + (( nb - 1 ) * strideT2), ONE, A, strideA1, offsetA + (( K + i ) * strideA1) + (i * strideA2) );
			ztrmv( 'lower', 'no-transpose', 'unit', i, A, strideA1, strideA2, offsetA + (K * strideA1), T, strideT1, offsetT + (( nb - 1 ) * strideT2) );
			zaxpy( i, NEGONE, T, strideT1, offsetT + (( nb - 1 ) * strideT2), A, strideA1, offsetA + (K * strideA1) + (i * strideA2) );
			oE = oA + (( K + i - 1 ) * sa1) + (( i - 1 ) * sa2);
			av[ oE ] = eiR;
			av[ oE + 1 ] = eiI;
		}
		zlarfg( N - K - i, A, offsetA + (( K + i ) * strideA1) + (i * strideA2), A, strideA1, offsetA + (Math.min( K + i + 1, N - 1 ) * strideA1) + (i * strideA2), tau, offsetTAU + (i * strideTAU) );
		oE = oA + (( K + i ) * sa1) + (i * sa2);
		eiR = av[ oE ];
		eiI = av[ oE + 1 ];
		av[ oE ] = 1.0;
		av[ oE + 1 ] = 0.0;
		zgemv( 'no-transpose', N - K, N - K - i, ONE, A, strideA1, strideA2, offsetA + (K * strideA1) + (( i + 1 ) * strideA2), A, strideA1, offsetA + (( K + i ) * strideA1) + (i * strideA2), ZERO, Y, strideY1, offsetY + (K * strideY1) + (i * strideY2) );
		zgemv( 'conjugate-transpose', N - K - i, i, ONE, A, strideA1, strideA2, offsetA + (( K + i ) * strideA1), A, strideA1, offsetA + (( K + i ) * strideA1) + (i * strideA2), ZERO, T, strideT1, offsetT + (i * strideT2) );
		zgemv( 'no-transpose', N - K, i, NEGONE, Y, strideY1, strideY2, offsetY + (K * strideY1), T, strideT1, offsetT + (i * strideT2), ONE, Y, strideY1, offsetY + (K * strideY1) + (i * strideY2) );
		oTau = ( offsetTAU + (i * strideTAU) ) * 2;
		SCALAR.re = tauv[ 2 * ( offsetTAU + (i * strideTAU) ) ];
		SCALAR.im = tauv[ ( 2 * ( offsetTAU + (i * strideTAU) ) ) + 1 ];
		zscal( N - K, SCALAR, Y, strideY1, offsetY + (K * strideY1) + (i * strideY2) );
		NEG_TAU.re = -tauv[ oTau ];
		NEG_TAU.im = -tauv[ oTau + 1 ];
		zscal( i, NEG_TAU, T, strideT1, offsetT + (i * strideT2) );
		ztrmv( 'upper', 'no-transpose', 'non-unit', i, T, strideT1, strideT2, offsetT, T, strideT1, offsetT + (i * strideT2) );
		tv = reinterpret( T, 0 );
		oTi = ( offsetT + (i * strideT1) + (i * strideT2) ) * 2;
		tv[ oTi ] = tauv[ oTau ];
		tv[ oTi + 1 ] = tauv[ oTau + 1 ];
	}
	oE = oA + (( K + nb - 1 ) * sa1) + (( nb - 1 ) * sa2);
	av[ oE ] = eiR;
	av[ oE + 1 ] = eiI;
	zlacpy( 'all', K, nb, A, strideA1, strideA2, offsetA + (1 * strideA2), Y, strideY1, strideY2, offsetY );
	ztrmm( 'right', 'lower', 'no-transpose', 'unit', K, nb, ONE, A, strideA1, strideA2, offsetA + (K * strideA1), Y, strideY1, strideY2, offsetY );
	if ( N > K + nb ) {
		zgemm( 'no-transpose', 'no-transpose', K, nb, N - K - nb, ONE, A, strideA1, strideA2, offsetA + (( 1 + nb ) * strideA2), A, strideA1, strideA2, offsetA + (( K + nb ) * strideA1), ONE, Y, strideY1, strideY2, offsetY );
	}
	ztrmm( 'right', 'upper', 'no-transpose', 'non-unit', K, nb, ONE, T, strideT1, strideT2, offsetT, Y, strideY1, strideY2, offsetY );
	return Y;
}
export default zlahr2;
