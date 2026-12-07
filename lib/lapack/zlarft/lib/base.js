/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztrmm from '../../../blas/ztrmm/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';


// VARIABLES //

const ONE = new Complex128( 1.0, 0.0 );
const NEG_ONE = new Complex128( -1.0, 0.0 ); // the reference passes the real NEG_ONE = -1.0D+0, converted to (-1, +0)


// MAIN //

/**
* Forms the triangular factor T of a complex block reflector H of order N, which is defined as a product of K elementary reflectors.
*
* If DIRECT = 'F', H = H(1) H(2) ... H(k) and T is upper triangular.
* If DIRECT = 'B', H = H(k) ... H(2) H(1) and T is lower triangular.
*
* T is formed recursively: K is split into halves of L = floor(K/2) and K-L
* reflectors, the T factor of each half is formed by a recursive call, and the
* off-diagonal block is assembled with ZTRMM/ZGEMM.
*
* @private
* @param {('forward'|'backward')} direct - `'forward'` or `'backward'`
* @param {('columnwise'|'rowwise')} storev - `'columnwise'` or `'rowwise'`
* @param {NonNegativeInteger} N - order of the block reflector
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {Complex128Array} V - matrix of reflector vectors
* @param {integer} strideV1 - stride of first dim of V (complex elements)
* @param {integer} strideV2 - stride of second dim of V (complex elements)
* @param {NonNegativeInteger} offsetV - starting index for V (in complex elements)
* @param {Complex128Array} TAU - array of scalar factors
* @param {integer} strideTAU - stride for TAU (in complex elements)
* @param {NonNegativeInteger} offsetTAU - starting index for TAU (in complex elements)
* @param {Complex128Array} T - output triangular matrix
* @param {integer} strideT1 - stride of first dim of T (complex elements)
* @param {integer} strideT2 - stride of second dim of T (complex elements)
* @param {NonNegativeInteger} offsetT - starting index for T (in complex elements)
* @returns {Complex128Array} `T`
*/
function zlarft( direct, storev, N, K, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT ) {
	let TAUv, dirf, colv, KL, Vv, Tv, iv, it, L, i, j;

	// Quick return if possible
	if ( N === 0 || K === 0 ) {
		return T;
	}

	// Base case
	if ( N === 1 || K === 1 ) {
		Tv = reinterpret( T, 0 );
		TAUv = reinterpret( TAU, 0 );
		Tv[ offsetT * 2 ] = TAUv[ offsetTAU * 2 ];
		Tv[ ( offsetT * 2 ) + 1 ] = TAUv[ ( offsetTAU * 2 ) + 1 ];
		return T;
	}

	// Beginning of the recursive call: L reflectors in one half, K-L in the other
	L = Math.floor( K / 2 );
	KL = K - L;

	dirf = ( direct === 'forward' );
	colv = ( storev === 'columnwise' );

	if ( dirf && colv ) {
		// QR: V is lower trapezoidal (N-by-K); T is upper triangular

		// T_{1,1}: factor of the first L reflectors
		zlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}: factor of the last K-L reflectors
		zlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), TAU, strideTAU, offsetTAU + ( L * strideTAU ), T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ) );

		// T_{1,2} = V_{2,1}^H
		Vv = reinterpret( V, 0 );
		Tv = reinterpret( T, 0 );
		for ( j = 0; j < L; j++ ) {
			for ( i = 0; i < KL; i++ ) {
				// T(j,L+i) = conj( V(L+i,j) )
				it = 2 * ( offsetT + ( j * strideT1 ) + ( ( L + i ) * strideT2 ) );
				iv = 2 * ( offsetV + ( ( L + i ) * strideV1 ) + ( j * strideV2 ) );
				Tv[ it ] = Vv[ iv ];
				Tv[ it + 1 ] = -Vv[ iv + 1 ];
			}
		}

		// T_{1,2} = T_{1,2} * V_{2,2} (unit lower triangular)
		ztrmm( 'right', 'lower', 'no-transpose', 'unit', L, KL, ONE, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = V_{3,1}^H * V_{3,2} + T_{1,2}
		zgemm( 'conjugate-transpose', 'no-transpose', L, KL, N - K, ONE, V, strideV1, strideV2, offsetV + ( K * strideV1 ), V, strideV1, strideV2, offsetV + ( K * strideV1 ) + ( L * strideV2 ), ONE, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = -T_{1,1} * T_{1,2}
		ztrmm( 'left', 'upper', 'no-transpose', 'non-unit', L, KL, NEG_ONE, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = T_{1,2} * T_{2,2}
		ztrmm( 'right', 'upper', 'no-transpose', 'non-unit', L, KL, ONE, T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );
	} else if ( dirf ) {
		// LQ: V is upper trapezoidal (K-by-N); T is upper triangular

		// T_{1,1}
		zlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}
		zlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), TAU, strideTAU, offsetTAU + ( L * strideTAU ), T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ) );

		// T_{1,2} = V_{1,2}
		zlacpy( 'all', L, KL, V, strideV1, strideV2, offsetV + ( L * strideV2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = T_{1,2} * V_{2,2}^H (unit upper triangular)
		ztrmm( 'right', 'upper', 'conjugate-transpose', 'unit', L, KL, ONE, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = V_{1,3} * V_{2,3}^H + T_{1,2}
		zgemm( 'no-transpose', 'conjugate-transpose', L, KL, N - K, ONE, V, strideV1, strideV2, offsetV + ( K * strideV2 ), V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( K * strideV2 ), ONE, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = -T_{1,1} * T_{1,2}
		ztrmm( 'left', 'upper', 'no-transpose', 'non-unit', L, KL, NEG_ONE, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = T_{1,2} * T_{2,2}
		ztrmm( 'right', 'upper', 'no-transpose', 'non-unit', L, KL, ONE, T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );
	} else if ( colv ) {
		// QL: V is "upper" trapezoidal with the unit triangle in its last K rows (N-by-K); T is lower triangular

		// T_{1,1}: factor of the first K-L reflectors
		zlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}: factor of the last L reflectors
		zlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV + ( KL * strideV2 ), TAU, strideTAU, offsetTAU + ( KL * strideTAU ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ) );

		// T_{2,1} = V_{2,2}^H
		Vv = reinterpret( V, 0 );
		Tv = reinterpret( T, 0 );
		for ( j = 0; j < KL; j++ ) {
			for ( i = 0; i < L; i++ ) {
				// T(K-L+i,j) = conj( V(N-K+j,K-L+i) )
				it = 2 * ( offsetT + ( ( KL + i ) * strideT1 ) + ( j * strideT2 ) );
				iv = 2 * ( offsetV + ( ( N - K + j ) * strideV1 ) + ( ( KL + i ) * strideV2 ) );
				Tv[ it ] = Vv[ iv ];
				Tv[ it + 1 ] = -Vv[ iv + 1 ];
			}
		}

		// T_{2,1} = T_{2,1} * V_{2,1} (unit upper triangular)
		ztrmm( 'right', 'upper', 'no-transpose', 'unit', L, KL, ONE, V, strideV1, strideV2, offsetV + ( ( N - K ) * strideV1 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = V_{1,2}^H * V_{1,1} + T_{2,1}
		zgemm( 'conjugate-transpose', 'no-transpose', L, KL, N - K, ONE, V, strideV1, strideV2, offsetV + ( KL * strideV2 ), V, strideV1, strideV2, offsetV, ONE, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = -T_{2,2} * T_{2,1}
		ztrmm( 'left', 'lower', 'no-transpose', 'non-unit', L, KL, NEG_ONE, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = T_{2,1} * T_{1,1}
		ztrmm( 'right', 'lower', 'no-transpose', 'non-unit', L, KL, ONE, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );
	} else {
		// RQ: V is "lower" trapezoidal with the unit triangle in its last K columns (K-by-N); T is lower triangular

		// T_{1,1}
		zlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}
		zlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV + ( KL * strideV1 ), TAU, strideTAU, offsetTAU + ( KL * strideTAU ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ) );

		// T_{2,1} = V_{2,2}
		zlacpy( 'all', L, KL, V, strideV1, strideV2, offsetV + ( KL * strideV1 ) + ( ( N - K ) * strideV2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = T_{2,1} * V_{1,2}^H (unit lower triangular)
		ztrmm( 'right', 'lower', 'conjugate-transpose', 'unit', L, KL, ONE, V, strideV1, strideV2, offsetV + ( ( N - K ) * strideV2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = V_{2,1} * V_{1,1}^H + T_{2,1}
		zgemm( 'no-transpose', 'conjugate-transpose', L, KL, N - K, ONE, V, strideV1, strideV2, offsetV + ( KL * strideV1 ), V, strideV1, strideV2, offsetV, ONE, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = -T_{2,2} * T_{2,1}
		ztrmm( 'left', 'lower', 'no-transpose', 'non-unit', L, KL, NEG_ONE, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = T_{2,1} * T_{1,1}
		ztrmm( 'right', 'lower', 'no-transpose', 'non-unit', L, KL, ONE, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );
	}
	return T;
}


// EXPORTS //

export default zlarft;
